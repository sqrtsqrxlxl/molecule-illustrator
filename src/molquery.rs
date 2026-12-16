//! MDL molfile support for the WP-I features, layered on the plain V2000 and
//! V3000 reader/writer (`files.rs`, `v3000.rs`):
//!
//! - atom queries: element lists (`L` + `M  ALS`, V3000 `[N,O]`), generic
//!   A / Q / X, substituents and free sites (`M  SUB`, `SUBST=`),
//!   unsaturation (`M  UNS`, `UNSAT=`), ring bond count (`M  RBC`, `RBCNT=`)
//!   and hydrogen count (atom block `hhh`, `HCOUNT=`);
//! - query bonds: types 5–8 and the topology column (`TOPO=`);
//! - polymer and multiple-group brackets as S-groups (SRU, MUL, COP, …);
//! - the chiral flag (Absolute stereo flag) and V3000 enhanced stereo
//!   collections `MDLV30/STEABS`, `STERELn`, `STERACn`;
//! - alternative groups and R-Logic as an RGfile (`$MDL`, `$RGP`,
//!   `M  RGP`, `M  LOG`, `M  APO`).
//!
//! Writing strips these features into a plain drawing, runs the plain writer
//! and patches its text; reading removes them from the text, runs the plain
//! reader and applies them to the result.
use crate::{
    brackets::{self, BracketData, RepeatPattern, Semantic, Usage},
    enhanced::{FlagKind, StereoFlag, StereoGroup},
    figures::{Figure, FigureKind, Pen},
    files::Result,
    model::*,
    query::*,
};
use emath::{vec2, Vec2 as V};
use std::cell::Cell;

thread_local! {
    /// Set while the plain reader/writer runs on stripped text or drawings.
    static INNER: Cell<bool> = const { Cell::new(false) };
}
fn inner<T>(f: impl FnOnce() -> T) -> T {
    let old = INNER.with(|c| c.replace(true));
    let r = f();
    INNER.with(|c| c.set(old));
    r
}
fn busy() -> bool {
    INNER.with(|c| c.get())
}

/// MDL bond type for a query bond type index (`crate::query::BOND_TYPES`).
const MDL_TYPE: [u8; 8] = [1, 2, 3, 8, 5, 6, 7, 4];
fn query_type(mdl: usize) -> Option<u8> {
    MDL_TYPE.iter().position(|&t| t as usize == mdl).map(|t| t as u8)
}

/// True when `d` carries anything this module writes.
pub fn features(d: &Doc) -> bool {
    d.atoms.iter().any(|a| {
        a.query.is_some()
            || a.free_sites.is_some()
            || a.stereo_group.is_some()
            || a.e == "[N,O]"
            || brackets::r_number(&a.e).is_some()
            || a.link.is_some()
    }) || d.bonds.iter().any(|b| is_query_bond(b.2))
        || !d.stereo_flags.is_empty()
        || brackets::enclosing(d).iter().any(|(k, _)| brackets::bracket(&d.figures[*k]).is_some())
        || d.figures.iter().any(|f| brackets::alt_group(f).is_some())
}

/// A bracket S-group being written.
struct SgOut {
    data: BracketData,
    label: String,
    atoms: Vec<usize>,
    xbonds: Vec<usize>,
    /// Left and right bracket lines, in drawing coordinates.
    lines: [[V; 2]; 2],
}
#[derive(Default)]
struct Info {
    lists: Vec<(usize, Vec<String>, bool)>,
    generic: Vec<(usize, String)>,
    rgp: Vec<(usize, u16)>,
    sub: Vec<(usize, i32)>,
    uns: Vec<usize>,
    rbc: Vec<(usize, i32)>,
    hcount: Vec<(usize, u8)>,
    qbonds: Vec<(usize, u8, u8)>,
    /// Link nodes: atom and repeat range (R4-5).
    links: Vec<(usize, (u8, u8))>,
    sgroups: Vec<SgOut>,
    groups: Vec<(usize, StereoGroup)>,
    chiral: bool,
    alts: Vec<(brackets::AltGroup, Vec<Vec<usize>>)>,
    /// Original atom → atom of the plain drawing; same for bonds.
    amap: Vec<Option<usize>>,
    bmap: Vec<Option<usize>>,
}

/// Neighbours of a link node, in bond order.
fn link_neighbours(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect()
}
fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}

/// The drawing without WP-I features, and the features.
fn plain(d: &Doc) -> (Doc, Info) {
    let mut p = d.clone();
    p.stereo_flags.clear();
    let mut info = Info {
        // Preferences ▸ ignore the top-level chiral flag (R4-3).
        chiral: d.stereo_flags.iter().any(|f| f.kind == FlagKind::Absolute)
            && !crate::prefs::lookup(|p| p.ignore_chiral_flag),
        ..Default::default()
    };
    for (i, a) in p.atoms.iter_mut().enumerate() {
        let q = a.query.take();
        if a.e == "[N,O]" {
            a.e = "N".into();
            info.lists.push((i, vec!["N".into(), "O".into()], false))
        }
        if let Some(n) = brackets::r_number(&a.e) {
            a.e = "C".into();
            info.rgp.push((i, n))
        }
        if let Some(q) = q.as_deref() {
            if !q.list.is_empty() {
                info.lists.push((i, q.list.clone(), q.not))
            } else if !q.name.is_empty() {
                info.generic.push((i, q.name.clone()))
            } else {
                match q.generic {
                    Generic::Any => info.generic.push((i, "A".into())),
                    Generic::Hetero => info.generic.push((i, "Q".into())),
                    Generic::Halogen => info.generic.push((i, "X".into())),
                    Generic::Element => {}
                }
            }
            if let Some(Count::Exactly(n)) = q.substituents {
                info.sub.push((i, if n == 0 { -1 } else { n.min(6) as i32 }))
            }
            match q.ring {
                Some(RingQ::Chain | RingQ::Bonds(0)) => info.rbc.push((i, -1)),
                Some(RingQ::Bonds(n)) if n >= 2 => info.rbc.push((i, n.min(4) as i32)),
                _ => {}
            }
            if q.unsaturated == Some(true) {
                info.uns.push(i)
            }
            if let Some(h) = q.hydrogens {
                info.hcount.push((i, h))
            }
        }
        if let Some(k) = a.free_sites.take() {
            // Free sites: as drawn (*0) or at most this many substituents.
            let v = if k == 0 { -2 } else { (degree(d, i) + k as usize).min(6) as i32 };
            info.sub.retain(|s| s.0 != i);
            info.sub.push((i, v))
        }
        if let Some(g) = a.stereo_group.take() {
            info.groups.push((i, g))
        }
        if let Some(r) = a.link.take() {
            info.links.push((i, r))
        }
        a.stereo_shown = None
    }
    for (k, b) in p.bonds.iter_mut().enumerate() {
        if is_query_bond(b.2) {
            let (t, topo) = decode(b.2);
            info.qbonds.push((k, t, topo));
            b.2 = match t {
                1 | 6 => 2,
                2 => 3,
                7 => 13,
                _ => 1,
            }
        }
    }
    let mut drop_figures = vec![];
    for (k, atoms) in brackets::enclosing(d) {
        let f = &d.figures[k];
        // Brackets without a usage stay plain graphics (not exportable).
        let Some(data) = brackets::bracket(f) else {
            continue;
        };
        let c = f.corners();
        info.sgroups.push(SgOut {
            data: data.clone(),
            label: f.label.clone(),
            xbonds: brackets::crossing(d, &atoms),
            atoms,
            lines: [[c[0], c[3]], [c[1], c[2]]],
        });
        drop_figures.push(k)
    }
    let mut gone = vec![];
    for (k, f) in d.figures.iter().enumerate() {
        if let Some(g) = brackets::alt_group(f) {
            let members = brackets::members(d, f);
            gone.extend(members.iter().flatten().copied());
            info.alts.push((g.clone(), members));
            drop_figures.push(k)
        }
    }
    drop_figures.sort_unstable();
    drop_figures.dedup();
    for k in drop_figures.into_iter().rev() {
        p.figures.remove(k);
    }
    gone.sort_unstable();
    gone.dedup();
    let mut next = 0;
    info.amap = (0..d.atoms.len())
        .map(|i| {
            (gone.binary_search(&i).is_err()).then(|| {
                next += 1;
                next - 1
            })
        })
        .collect();
    let mut next = 0;
    info.bmap = d
        .bonds
        .iter()
        .map(|b| {
            (info.amap[b.0].is_some() && info.amap[b.1].is_some()).then(|| {
                next += 1;
                next - 1
            })
        })
        .collect();
    if !gone.is_empty() {
        p.remove(gone)
    }
    (p, info)
}

fn field(s: &str, a: usize, b: usize) -> i64 {
    s.get(a..b.min(s.len())).and_then(|x| x.trim().parse().ok()).unwrap_or(0)
}
fn set_cols(line: &mut String, a: usize, b: usize, value: &str) {
    while line.len() < b {
        line.push(' ')
    }
    line.replace_range(a..b, &format!("{value:>w$}", w = b - a)[..b - a]);
}
fn set_symbol(line: &mut String, sym: &str) {
    while line.len() < 34 {
        line.push(' ')
    }
    line.replace_range(31..34, &format!("{sym:<3}"));
}
fn pairs(key: &str, items: &[(usize, i32)]) -> String {
    let mut s = String::new();
    for chunk in items.chunks(8) {
        s += &format!("M  {key}{:3}", chunk.len());
        for (a, v) in chunk {
            s += &format!(" {:3} {v:3}", a + 1)
        }
        s.push('\n')
    }
    s
}
fn lists(key: &str, sg: usize, items: &[usize]) -> String {
    let mut s = String::new();
    for chunk in items.chunks(15) {
        s += &format!("M  {key} {sg:3}{:3}", chunk.len());
        for a in chunk {
            s += &format!(" {:3}", a + 1)
        }
        s.push('\n')
    }
    s
}
fn mdl_point(p: V) -> (f32, f32) {
    (p.x / 32., -p.y / 32.)
}

/// `Doc::to_mol` for drawings with WP-I features (None otherwise).
pub fn write_v2000(d: &Doc) -> Option<Result<String>> {
    if busy() || !features(d) {
        return None;
    }
    Some(inner(|| write2(d)))
}
fn write2(d: &Doc) -> Result<String> {
    // V2000 has no multicenter bonds: drop the attachment nodes first, so
    // the atom numbers in the `M  ` lines match the atom block (a node
    // with free sites used to point past the last atom).
    let bare;
    let d = if d.attachments.is_empty() {
        d
    } else {
        bare = crate::attach::without_nodes(d);
        &bare
    };
    let (p, info) = plain(d);
    let text = p.to_mol()?;
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    if lines.len() < 5 {
        return Err("Bad molfile".into());
    }
    let n = field(&lines[3], 0, 3) as usize;
    if info.chiral {
        set_cols(&mut lines[3], 12, 15, "1")
    }
    let am = |i: usize| info.amap[i];
    for (i, ..) in &info.lists {
        if let Some(j) = am(*i) {
            set_symbol(&mut lines[4 + j], "L")
        }
    }
    for (i, sym) in &info.generic {
        if let Some(j) = am(*i) {
            set_symbol(&mut lines[4 + j], sym)
        }
    }
    for &(i, _) in &info.rgp {
        if let Some(j) = am(i) {
            set_symbol(&mut lines[4 + j], "R#")
        }
    }
    for &(i, h) in &info.hcount {
        if let Some(j) = am(i) {
            set_cols(&mut lines[4 + j], 42, 45, &(h as u32 + 1).to_string())
        }
    }
    for &(k, t, topo) in &info.qbonds {
        if let Some(j) = info.bmap[k] {
            let l = &mut lines[4 + n + j];
            set_cols(l, 6, 9, &MDL_TYPE[t as usize].to_string());
            set_cols(l, 9, 12, "0");
            set_cols(l, 15, 18, &topo.to_string())
        }
    }
    let mut props = String::new();
    for (i, syms, not) in &info.lists {
        if let Some(j) = am(*i) {
            props += &format!("M  ALS {:3}{:3} {} ", j + 1, syms.len(), if *not { "T" } else { "F" });
            for s in syms {
                props += &format!("{s:<4}")
            }
            props = props.trim_end().to_string() + "\n";
        }
    }
    let mapped = |v: &[(usize, i32)]| -> Vec<(usize, i32)> {
        v.iter().filter_map(|&(i, x)| am(i).map(|j| (j, x))).collect()
    };
    props += &pairs("SUB", &mapped(&info.sub));
    props += &pairs("UNS", &mapped(&info.uns.iter().map(|&i| (i, 1)).collect::<Vec<_>>()));
    props += &pairs("RBC", &mapped(&info.rbc));
    // Link nodes: V2000 keeps the maximum count only (R4-5).
    for &(i, (_, hi)) in &info.links {
        if let Some(j) = am(i) {
            let nb: Vec<usize> = link_neighbours(d, i).into_iter().filter_map(am).collect();
            let mut l = format!("M  LIN  1 {:3} {:3}", j + 1, hi);
            for x in nb.iter().take(2) {
                l += &format!(" {:3}", x + 1)
            }
            props += &l;
            props.push('\n')
        }
    }
    props += &pairs(
        "RGP",
        &mapped(&info.rgp.iter().map(|&(i, r)| (i, r as i32)).collect::<Vec<_>>()),
    );
    for (g, _) in &info.alts {
        props += &format!(
            "M  LOG  1 {:3} {:3} {:3}   {}\n",
            g.number,
            g.if_then,
            u8::from(g.rest_h),
            g.occurrence.trim()
        )
    }
    let base = lines
        .iter()
        .filter(|l| l.starts_with("M  STY"))
        .map(|l| l.split_whitespace().filter(|t| *t == "SUP").count())
        .sum::<usize>();
    for (k, sg) in info.sgroups.iter().enumerate() {
        let s = base + k + 1;
        let (ty, sub) = sg.data.usage.mdl();
        props += &format!("M  STY  1 {s:3} {ty}\n");
        if let Some(sub) = sub {
            props += &format!("M  SST  1 {s:3} {sub}\n")
        }
        let atoms: Vec<usize> = sg.atoms.iter().filter_map(|&i| am(i)).collect();
        let xbonds: Vec<usize> = sg.xbonds.iter().filter_map(|&b| info.bmap[b]).collect();
        props += &lists("SAL", s, &atoms);
        if matches!(sg.data.usage, Usage::Multiple(_)) {
            props += &lists("SPA", s, &atoms)
        }
        props += &lists("SBL", s, &xbonds);
        let label = match sg.data.usage {
            Usage::Multiple(n) => n.to_string(),
            Usage::Sru | Usage::Generic | Usage::Unspecified => sg.label.trim().to_string(),
            _ => String::new(),
        };
        if !label.is_empty() {
            props += &format!("M  SMT {s:3} {label}\n")
        }
        if matches!(ty, "SRU" | "COP") {
            props += &format!("M  SCN  1 {s:3} {}\n", sg.data.pattern.mdl())
        }
        for line in &sg.lines {
            let (x1, y1) = mdl_point(line[0]);
            let (x2, y2) = mdl_point(line[1]);
            props += &format!("M  SDI {s:3}  4{x1:10.4}{y1:10.4}{x2:10.4}{y2:10.4}\n")
        }
    }
    let end = lines.iter().rposition(|l| l.starts_with("M  END")).ok_or("Missing M  END")?;
    let mut out = lines[..end].join("\n");
    out.push('\n');
    out += &props;
    out += "M  END\n";
    if info.alts.is_empty() {
        return Ok(out);
    }
    rgfile(d, &out, &info)
}
/// Wraps a root molfile and the alternative groups in an RGfile.
fn rgfile(d: &Doc, root: &str, info: &Info) -> Result<String> {
    let root_lines: Vec<&str> = root.lines().collect();
    let mut s = String::from("$MDL  REV  1\n$MOL\n$HDR\n");
    for l in &root_lines[..3] {
        s += l;
        s.push('\n')
    }
    s += "$END HDR\n$CTAB\n";
    for l in &root_lines[3..] {
        s += l;
        s.push('\n')
    }
    s += "$END CTAB\n";
    let mut alts: Vec<_> = info.alts.iter().collect();
    alts.sort_by_key(|a| a.0.number);
    for (g, members) in alts {
        s += &format!("$RGP\n{:4}\n", g.number);
        for ids in members {
            let sub = d.subset(ids);
            let text = write2(&sub)?;
            let mut lines: Vec<&str> = text.lines().skip(3).collect();
            let end = lines.iter().rposition(|l| l.starts_with("M  END")).ok_or("Missing M  END")?;
            lines.truncate(end);
            s += "$CTAB\n";
            for l in lines {
                s += l;
                s.push('\n')
            }
            let apo: Vec<(usize, i32)> = d
                .symbols
                .iter()
                .filter(|x| x.kind == crate::symbols::SymKind::Diamond)
                .filter_map(|x| ids.iter().position(|&i| i == x.atom).map(|j| (j, x.n.clamp(1, 2) as i32)))
                .collect();
            s += &pairs("APO", &apo);
            s += "M  END\n$END CTAB\n";
        }
        s += "$END RGP\n";
    }
    Ok(s + "$END MOL\n")
}

/// `crate::v3000::write` for drawings with WP-I features (None otherwise).
pub fn write_v3000(d: &Doc) -> Option<Result<String>> {
    if busy() || !features(d) {
        return None;
    }
    Some(inner(|| write3(d)))
}
fn quote(s: &str) -> String {
    if s.is_empty() || s.contains(' ') || s.contains('"') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}
fn v3list(v: &[usize]) -> String {
    format!("({}{})", v.len(), v.iter().map(|x| format!(" {}", x + 1)).collect::<String>())
}
/// Splits a V3000 line longer than 80 characters with `-` continuations.
fn wrap(line: &str) -> String {
    if line.len() <= 80 {
        return format!("{line}\n");
    }
    let mut out = String::new();
    let mut cur = String::new();
    for word in line.split(' ') {
        if !cur.is_empty() && cur.len() + word.len() + 2 > 80 {
            out += &format!("{cur} -\n");
            cur = "M  V30 ".into()
        } else if !cur.is_empty() && !cur.ends_with("V30 ") {
            cur.push(' ')
        }
        cur += word
    }
    out + &cur + "\n"
}
fn write3(d: &Doc) -> Result<String> {
    if d.figures.iter().any(|f| brackets::alt_group(f).is_some()) {
        return Err("Alternative groups are written to MOL V2000 (RGfile); use Save As MOL".into());
    }
    let (p, info) = plain(d);
    let text = crate::v3000::write(&p)?;
    let inv_a: Vec<usize> = (0..info.amap.len()).filter(|&i| info.amap[i].is_some()).collect();
    let inv_b: Vec<usize> = (0..info.bmap.len()).filter(|&k| info.bmap[k].is_some()).collect();
    // Collections: explicit groups, then Racemic / Relative flags.
    let mut abs = vec![];
    let mut or: std::collections::BTreeMap<u8, Vec<usize>> = Default::default();
    let mut and: std::collections::BTreeMap<u8, Vec<usize>> = Default::default();
    for &(i, g) in &info.groups {
        match g {
            StereoGroup::Abs => abs.push(i),
            StereoGroup::Or(n) => or.entry(n).or_default().push(i),
            StereoGroup::And(n) => and.entry(n).or_default().push(i),
        }
    }
    if d.stereo_flags.iter().any(|f| f.kind != FlagKind::Absolute) {
        let centres: Vec<usize> = d.stereo().centres.iter().map(|c| c.0).collect();
        for f in &d.stereo_flags {
            let comp = d.component(f.atom);
            let free: Vec<usize> = centres
                .iter()
                .copied()
                .filter(|i| comp.contains(i) && !info.groups.iter().any(|g| g.0 == *i))
                .collect();
            if free.is_empty() {
                continue;
            }
            match f.kind {
                FlagKind::Racemic => {
                    let n = and.keys().max().map_or(1, |n| n + 1);
                    and.insert(n, free);
                }
                FlagKind::Relative => {
                    let n = or.keys().max().map_or(1, |n| n + 1);
                    or.insert(n, free);
                }
                FlagKind::Absolute => {}
            }
        }
    }
    let mapped = |v: &[usize]| -> Vec<usize> { v.iter().filter_map(|&i| info.amap[i]).collect() };
    let mut collection = vec![];
    // Preferences ▸ leave out the default Abs collection (R4-3).
    if !abs.is_empty() && !crate::prefs::lookup(|p| p.mdl_suppress_abs) {
        collection.push(format!("M  V30 MDLV30/STEABS ATOMS={}", v3list(&mapped(&abs))))
    }
    for (n, v) in &or {
        collection.push(format!("M  V30 MDLV30/STEREL{n} ATOMS={}", v3list(&mapped(v))))
    }
    for (n, v) in &and {
        collection.push(format!("M  V30 MDLV30/STERAC{n} ATOMS={}", v3list(&mapped(v))))
    }
    // S-groups.
    let existing = text.lines().filter(|l| l.contains(" SUP ") && l.starts_with("M  V30 ")).count();
    let mut sgroups = vec![];
    for (k, sg) in info.sgroups.iter().enumerate() {
        let (ty, sub) = sg.data.usage.mdl();
        let atoms = mapped(&sg.atoms);
        let xb: Vec<usize> = sg.xbonds.iter().filter_map(|&b| info.bmap[b]).collect();
        let mut l = format!("M  V30 {} {ty} 0 ATOMS={}", existing + k + 1, v3list(&atoms));
        if !xb.is_empty() {
            l += &format!(" XBONDS={}", v3list(&xb))
        }
        if let Some(sub) = sub {
            l += &format!(" SUBTYPE={sub}")
        }
        if matches!(ty, "SRU" | "COP") {
            l += &format!(" CONNECT={}", sg.data.pattern.mdl())
        }
        match sg.data.usage {
            Usage::Multiple(n) => l += &format!(" MULT={n} PATOMS={}", v3list(&atoms)),
            Usage::Sru | Usage::Generic | Usage::Unspecified if !sg.label.trim().is_empty() => {
                l += &format!(" LABEL={}", quote(sg.label.trim()))
            }
            _ => {}
        }
        for line in &sg.lines {
            let (x1, y1) = mdl_point(line[0]);
            let (x2, y2) = mdl_point(line[1]);
            l += &format!(" BRKXYZ=(9 {x1:.4} {y1:.4} 0 {x2:.4} {y2:.4} 0 0 0 0)")
        }
        sgroups.push(l)
    }
    let mut out = String::new();
    let mut section = String::new();
    let mut sgroup_block = false;
    for line in text.lines() {
        let body = line.strip_prefix("M  V30 ");
        let t: Vec<&str> = body.map(|b| b.split_whitespace().collect()).unwrap_or_default();
        match (t.first().copied(), t.get(1).copied()) {
            (Some("BEGIN"), s) => {
                section = s.unwrap_or("").to_string();
                if section == "SGROUP" {
                    sgroup_block = true
                }
                out += &format!("{line}\n");
                continue;
            }
            (Some("END"), Some("SGROUP")) => {
                for l in &sgroups {
                    out += &wrap(l)
                }
                section.clear();
                out += &format!("{line}\n");
                continue;
            }
            (Some("END"), Some("BOND")) => {
                section.clear();
                out += &format!("{line}\n");
                if !sgroups.is_empty() && !text.contains("M  V30 BEGIN SGROUP") {
                    out += "M  V30 BEGIN SGROUP\n";
                    for l in &sgroups {
                        out += &wrap(l)
                    }
                    out += "M  V30 END SGROUP\n";
                }
                continue;
            }
            (Some("END"), Some("CTAB")) => {
                for &(i, (lo, hi)) in &info.links {
                    let Some(j) = info.amap[i] else { continue };
                    let nb: Vec<usize> = link_neighbours(d, i).into_iter().filter_map(|x| info.amap[x]).collect();
                    let mut l = format!("M  V30 LINKNODE {lo} {hi} {}", nb.len());
                    for x in nb {
                        l += &format!(" {} {}", j + 1, x + 1)
                    }
                    out += &wrap(&l)
                }
                if !collection.is_empty() {
                    out += "M  V30 BEGIN COLLECTION\n";
                    for l in &collection {
                        out += &wrap(l)
                    }
                    out += "M  V30 END COLLECTION\n";
                }
                out += &format!("{line}\n");
                continue;
            }
            (Some("COUNTS"), _) => {
                let mut v: Vec<String> = t.iter().map(|x| x.to_string()).collect();
                while v.len() < 6 {
                    v.push("0".into())
                }
                let nsg: usize = v[3].parse().unwrap_or(0);
                v[3] = (nsg + sgroups.len()).to_string();
                if info.chiral {
                    v[5] = "1".into()
                }
                out += &format!("M  V30 {}\n", v.join(" "));
                continue;
            }
            _ => {}
        }
        let idx = t.first().and_then(|x| x.parse::<usize>().ok());
        match (section.as_str(), idx) {
            ("ATOM", Some(j)) if t.len() >= 6 => {
                let Some(&i) = inv_a.get(j - 1) else {
                    out += &format!("{line}\n");
                    continue;
                };
                let mut v: Vec<String> = t.iter().map(|x| x.to_string()).collect();
                if let Some((_, syms, not)) = info.lists.iter().find(|x| x.0 == i) {
                    v[1] = format!("{}[{}]", if *not { "NOT" } else { "" }, syms.join(","))
                }
                if let Some((_, g)) = info.generic.iter().find(|x| x.0 == i) {
                    v[1] = g.clone()
                }
                if let Some(&(_, r)) = info.rgp.iter().find(|x| x.0 == i) {
                    v[1] = "R#".into();
                    v.push(format!("RGROUPS=(1 {r})"))
                }
                if let Some(&(_, s)) = info.sub.iter().find(|x| x.0 == i) {
                    v.push(format!("SUBST={s}"))
                }
                if info.uns.contains(&i) {
                    v.push("UNSAT=1".into())
                }
                if let Some(&(_, r)) = info.rbc.iter().find(|x| x.0 == i) {
                    v.push(format!("RBCNT={r}"))
                }
                if let Some(&(_, h)) = info.hcount.iter().find(|x| x.0 == i) {
                    v.push(format!("HCOUNT={}", if h == 0 { -1 } else { h as i32 }))
                }
                out += &wrap(&format!("M  V30 {}", v.join(" ")))
            }
            ("BOND", Some(j)) if t.len() >= 4 => {
                let Some(&k) = inv_b.get(j - 1) else {
                    out += &format!("{line}\n");
                    continue;
                };
                let mut v: Vec<String> = t.iter().map(|x| x.to_string()).collect();
                if let Some(&(_, ty, topo)) = info.qbonds.iter().find(|x| x.0 == k) {
                    v[1] = MDL_TYPE[ty as usize].to_string();
                    v.retain(|x| !x.starts_with("CFG="));
                    if topo > 0 {
                        v.push(format!("TOPO={topo}"))
                    }
                }
                out += &wrap(&format!("M  V30 {}", v.join(" ")))
            }
            _ => out += &format!("{line}\n"),
        }
    }
    let _ = sgroup_block;
    Ok(out)
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------

/// A bracket S-group being read.
#[derive(Default, Debug)]
struct SgIn {
    ty: String,
    subtype: Option<String>,
    atoms: Vec<usize>,
    patoms: Vec<usize>,
    label: String,
    mult: Option<u16>,
    pattern: Option<String>,
    sdi: Vec<[V; 2]>,
}
#[derive(Default, Debug)]
struct Extras {
    lists: Vec<(usize, Vec<String>, bool)>,
    generic: Vec<(usize, Generic)>,
    rgp: Vec<(usize, u16)>,
    rgp_atoms: Vec<usize>,
    sub: Vec<(usize, i32)>,
    uns: Vec<usize>,
    rbc: Vec<(usize, i32)>,
    hcount: Vec<(usize, u8)>,
    qbonds: Vec<(usize, u8, u8)>,
    /// Named generics (AH, ARY…) and link nodes (R4-5).
    names: Vec<(usize, String)>,
    links: Vec<(usize, u8, u8)>,
    sgroups: Vec<SgIn>,
    groups: Vec<(usize, StereoGroup)>,
    chiral: bool,
    logic: Vec<brackets::AltGroup>,
    apo: Vec<(usize, u8)>,
}
impl Extras {
    fn is_empty(&self) -> bool {
        self.lists.is_empty()
            && self.generic.is_empty()
            && self.rgp_atoms.is_empty()
            && self.sub.is_empty()
            && self.uns.is_empty()
            && self.rbc.is_empty()
            && self.hcount.is_empty()
            && self.qbonds.is_empty()
            && self.sgroups.is_empty()
            && self.groups.is_empty()
            && !self.chiral
            && self.logic.is_empty()
            && self.apo.is_empty()
            && self.names.is_empty()
            && self.links.is_empty()
    }
}
fn generic_of(sym: &str) -> Option<Generic> {
    match sym {
        "A" | "AH" => Some(Generic::Any),
        "Q" | "QH" => Some(Generic::Hetero),
        "X" | "XH" => Some(Generic::Halogen),
        _ => None,
    }
}

/// `Doc::mol` for molfiles with WP-I features (None otherwise).
pub fn read(s: &str) -> Option<Result<Doc>> {
    if busy() {
        return None;
    }
    if s.trim_start().starts_with("$MDL") {
        return Some(inner(|| read_rgfile(s)));
    }
    let hdr = s.lines().nth(3)?;
    let scanned = if hdr.contains("V3000") {
        scan_v3000(s)
    } else if hdr.contains("V2000") {
        scan_v2000(s)
    } else {
        return None;
    };
    match scanned {
        Ok((_, ex)) if ex.is_empty() => None,
        Ok((text, ex)) => Some(inner(|| finish(&text, &ex))),
        Err(e) => Some(Err(e)),
    }
}
fn finish(text: &str, ex: &Extras) -> Result<Doc> {
    let mut d = Doc::parse(text, "mol")?;
    apply(&mut d, ex)?;
    d.validate()
}
/// Reads any molfile with or without WP-I features (inside `inner`).
fn parse_any(s: &str) -> Result<Doc> {
    let hdr = s.lines().nth(3).unwrap_or("");
    let (text, ex) = if hdr.contains("V3000") { scan_v3000(s)? } else { scan_v2000(s)? };
    finish(&text, &ex)
}

fn scan_v2000(s: &str) -> Result<(String, Extras)> {
    let mut ex = Extras::default();
    let mut lines: Vec<String> = s.lines().map(str::to_string).collect();
    if lines.len() < 4 {
        return Err("Missing counts".into());
    }
    let n = field(&lines[3], 0, 3) as usize;
    let m = field(&lines[3], 3, 6) as usize;
    if lines.len() < 4 + n + m {
        return Err("Missing atom or bond".into());
    }
    ex.chiral = field(&lines[3], 12, 15) == 1;
    if ex.chiral {
        set_cols(&mut lines[3], 12, 15, "0")
    }
    for i in 0..n {
        let l = &mut lines[4 + i];
        let sym = l.get(31..34).unwrap_or("").trim().to_string();
        if sym == "L" {
            set_symbol(l, "C")
        } else if crate::query_ext::is_named(&sym) {
            ex.names.push((i, sym.clone()));
            set_symbol(l, "C")
        } else if let Some(g) = generic_of(&sym) {
            ex.generic.push((i, g));
            set_symbol(l, "C")
        } else if sym == "R#" {
            ex.rgp_atoms.push(i);
            set_symbol(l, "C")
        }
        let h = field(l, 42, 45);
        if h > 0 {
            ex.hcount.push((i, (h - 1).clamp(0, 9) as u8));
            set_cols(l, 42, 45, "0")
        }
    }
    for j in 0..m {
        let l = &mut lines[4 + n + j];
        let ty = field(l, 6, 9) as usize;
        let topo = field(l, 15, 18).clamp(0, 2) as u8;
        if (5..=8).contains(&ty) || topo > 0 {
            if let Some(t) = query_type(ty) {
                ex.qbonds.push((j, t, topo));
                if ty != 4 {
                    set_cols(l, 6, 9, "1");
                    set_cols(l, 9, 12, "0")
                }
            }
            set_cols(l, 15, 18, "0")
        }
    }
    // S-groups other than superatoms belong to brackets.
    let mut mine: std::collections::BTreeMap<usize, SgIn> = Default::default();
    for l in &lines[4 + n + m..] {
        if l.starts_with("M  STY") {
            let t: Vec<&str> = l.split_whitespace().skip(3).collect();
            for p in t.chunks(2) {
                if let [i, ty] = p {
                    if *ty != "SUP" && *ty != "DAT" {
                        let i: usize = i.parse().map_err(|_| "Bad STY line")?;
                        mine.insert(i, SgIn { ty: ty.to_string(), ..Default::default() });
                    }
                }
            }
        }
    }
    let mut keep = vec![];
    for l in lines.drain(4 + n + m..) {
        let key = l.get(0..6).unwrap_or("");
        let t: Vec<&str> = l.split_whitespace().collect();
        let num = |x: &str| x.parse::<i64>().map_err(|_| format!("Bad {key} line"));
        match key {
            "M  ALS" => {
                let atom = field(&l, 7, 10) as usize;
                let count = field(&l, 10, 13) as usize;
                let not = l.get(14..15) == Some("T");
                let syms: Vec<String> = (0..count)
                    .filter_map(|k| l.get(16 + 4 * k..(20 + 4 * k).min(l.len())))
                    .map(|x| x.trim().to_string())
                    .filter(|x| atomic_number(x).is_some())
                    .collect();
                if atom == 0 || atom > n || syms.is_empty() {
                    return Err("Bad ALS line".into());
                }
                ex.lists.push((atom - 1, syms, not))
            }
            "M  SUB" | "M  UNS" | "M  RBC" | "M  RGP" | "M  APO" => {
                for p in t.get(3..).unwrap_or(&[]).chunks(2) {
                    if let [a, v] = p {
                        let a = num(a)? as usize;
                        let v = num(v)?;
                        if a == 0 || a > n {
                            return Err(format!("Bad {key} atom"));
                        }
                        let a = a - 1;
                        match key {
                            "M  SUB" => ex.sub.push((a, v as i32)),
                            "M  UNS" if v > 0 => ex.uns.push(a),
                            "M  RBC" => ex.rbc.push((a, v as i32)),
                            "M  RGP" => ex.rgp.push((a, v.clamp(1, 32) as u16)),
                            "M  APO" => ex.apo.push((a, v.clamp(0, 3) as u8)),
                            _ => {}
                        }
                    }
                }
            }
            "M  LIN" => {
                // `M  LIN  n aaa vvv bb1 bb2`: atom, maximum repeats.
                let v: Vec<i64> = t.iter().skip(3).filter_map(|x| x.parse().ok()).collect();
                if let [a, hi, ..] = v[..] {
                    if a == 0 || a as usize > n {
                        return Err("Bad LIN atom".into());
                    }
                    ex.links.push((a as usize - 1, 1, hi.clamp(1, 20) as u8))
                }
            }
            "M  LOG" => {
                if t.len() >= 6 {
                    ex.logic.push(brackets::AltGroup {
                        number: num(t[3])?.clamp(1, 32) as u16,
                        if_then: num(t[4])?.clamp(0, 32) as u16,
                        rest_h: num(t[5])? == 1,
                        occurrence: t[6..].join("").chars().take(32).collect::<String>(),
                    })
                }
            }
            "M  STY" => {
                let rest: Vec<&str> = t
                    .iter()
                    .skip(3)
                    .copied()
                    .collect::<Vec<_>>()
                    .chunks(2)
                    .filter(|p| p.len() == 2 && !mine.contains_key(&p[0].parse::<usize>().unwrap_or(0)))
                    .flatten()
                    .copied()
                    .collect();
                if !rest.is_empty() {
                    let mut s = format!("M  STY{:3}", rest.len() / 2);
                    for p in rest.chunks(2) {
                        s += &format!(" {:>3} {}", p[0], p[1])
                    }
                    keep.push(s)
                }
            }
            "M  SST" | "M  SCN" | "M  SLB" | "M  SDS" | "M  SNC" | "M  SBV" => {
                let mut others = vec![];
                for p in t.get(3..).unwrap_or(&[]).chunks(2) {
                    if let [i, v] = p {
                        let i: usize = i.parse().unwrap_or(0);
                        match mine.get_mut(&i) {
                            Some(sg) if key == "M  SST" => sg.subtype = Some(v.to_string()),
                            Some(sg) if key == "M  SCN" => sg.pattern = Some(v.to_string()),
                            Some(_) => {}
                            None => others.push((i, v.to_string())),
                        }
                    }
                }
                if key == "M  SDS" || !others.is_empty() {
                    if mine.is_empty() || key == "M  SDS" {
                        keep.push(l.clone())
                    } else {
                        let mut s = format!("{key}{:3}", others.len());
                        for (i, v) in others {
                            s += &format!(" {i:3} {v}")
                        }
                        keep.push(s)
                    }
                }
            }
            "M  SAL" | "M  SBL" | "M  SPA" | "M  SMT" | "M  SDI" => {
                let i: usize = t.get(2).and_then(|x| x.parse().ok()).unwrap_or(0);
                let Some(sg) = mine.get_mut(&i) else {
                    keep.push(l.clone());
                    continue;
                };
                match key {
                    "M  SAL" | "M  SPA" => {
                        let ids = t.get(4..).unwrap_or(&[]).iter().map(|x| num(x).map(|v| v as usize));
                        for a in ids {
                            let a = a?;
                            if a == 0 || a > n {
                                return Err("Bad S-group atom".into());
                            }
                            if key == "M  SAL" { sg.atoms.push(a - 1) } else { sg.patoms.push(a - 1) }
                        }
                    }
                    "M  SMT" => {
                        sg.label = l.get(10..).unwrap_or("").trim().chars().take(64).collect();
                        sg.mult = sg.label.parse::<f32>().ok().map(|v| v as u16)
                    }
                    "M  SDI" => {
                        let v: Vec<f32> = t.get(4..).unwrap_or(&[]).iter().filter_map(|x| x.parse().ok()).collect();
                        if let [x1, y1, x2, y2] = v[..] {
                            sg.sdi.push([vec2(x1, -y1) * 32., vec2(x2, -y2) * 32.])
                        }
                    }
                    _ => {}
                }
            }
            _ => keep.push(l),
        }
    }
    ex.sgroups = mine.into_values().collect();
    ex.rgp.retain(|r| ex.rgp_atoms.contains(&r.0));
    lines.extend(keep);
    Ok((lines.join("\n") + "\n", ex))
}

/// V3000 field list, keeping `(…)` lists and quoted strings whole.
fn tokens(s: &str) -> Vec<String> {
    let mut out = vec![];
    let mut cur = String::new();
    let (mut depth, mut quoted) = (0, false);
    for c in s.chars() {
        match c {
            '"' => {
                quoted = !quoted;
                cur.push(c)
            }
            '(' if !quoted => {
                depth += 1;
                cur.push(c)
            }
            ')' if !quoted => {
                depth -= 1;
                cur.push(c)
            }
            c if c.is_whitespace() && depth == 0 && !quoted => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur))
                }
            }
            _ => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur)
    }
    out
}
fn v3_items(s: &str) -> Result<Vec<usize>> {
    let inner = s.trim_start_matches('(').trim_end_matches(')');
    let v: Vec<usize> = inner
        .split_whitespace()
        .map(|x| x.parse::<usize>().map_err(|_| "Bad V3000 list".to_string()))
        .collect::<Result<_>>()?;
    match v.split_first() {
        Some((&n, rest)) if rest.len() == n => Ok(rest.to_vec()),
        _ => Err("V3000 list count mismatch".into()),
    }
}
fn scan_v3000(s: &str) -> Result<(String, Extras)> {
    let mut ex = Extras::default();
    // Logical lines: continuations joined.
    let mut lines: Vec<String> = vec![];
    let mut cont = false;
    for l in s.lines() {
        match l.strip_prefix("M  V30 ") {
            Some(body) => {
                let (b, more) = match body.trim_end().strip_suffix('-') {
                    Some(b) => (b.to_string(), true),
                    None => (body.trim_end().to_string(), false),
                };
                if cont {
                    lines.last_mut().unwrap().push_str(&b)
                } else {
                    lines.push(format!("M  V30 {b}"))
                }
                cont = more
            }
            None => {
                cont = false;
                lines.push(l.to_string())
            }
        }
    }
    if lines.iter().any(|l| l.starts_with("M  V30 BEGIN RGROUP")) {
        return Err("V3000 R-group blocks are not supported; open an RGfile (V2000)".into());
    }
    let mut out = vec![];
    let mut section = String::new();
    let (mut atom, mut bond) = (0usize, 0usize);
    for l in lines {
        let Some(body) = l.strip_prefix("M  V30 ") else {
            out.push(l);
            continue;
        };
        let mut t = tokens(body);
        let kv = |t: &[String], k: &str| {
            t.iter()
                .find_map(|x| x.strip_prefix(k).and_then(|r| r.strip_prefix('=')))
                .map(str::to_string)
        };
        match t.first().map(String::as_str) {
            Some("BEGIN") => {
                section = t.get(1).cloned().unwrap_or_default();
                if section == "COLLECTION" {
                    continue;
                }
                out.push(l);
                continue;
            }
            Some("END") => {
                let was = std::mem::take(&mut section);
                if was == "COLLECTION" {
                    continue;
                }
                out.push(l);
                continue;
            }
            Some("LINKNODE") => {
                let v: Vec<usize> = t.iter().skip(1).filter_map(|x| x.parse().ok()).collect();
                if v.len() >= 5 {
                    let lo = v[0].clamp(1, 20) as u8;
                    let hi = v[1].clamp(lo as usize, 20) as u8;
                    if v[3] >= 1 {
                        ex.links.push((v[3] - 1, lo, hi))
                    }
                }
                continue;
            }
            Some("COUNTS") => {
                if t.get(5).map(String::as_str) == Some("1") {
                    ex.chiral = true;
                    t[5] = "0".into()
                }
                out.push(format!("M  V30 {}", t.join(" ")));
                continue;
            }
            _ => {}
        }
        match section.as_str() {
            "ATOM" if t.len() >= 6 => {
                let i = atom;
                atom += 1;
                let sym = t[1].clone();
                let (not, inner) = match (sym.strip_prefix("NOT["), sym.strip_prefix('[')) {
                    (Some(r), _) => (true, r.strip_suffix(']')),
                    (None, Some(r)) => (false, r.strip_suffix(']')),
                    _ => (false, None),
                };
                if let Some(inner) = inner {
                    let syms: Vec<String> = inner
                        .split(',')
                        .map(|x| x.trim().to_string())
                        .filter(|x| atomic_number(x).is_some())
                        .collect();
                    if syms.is_empty() {
                        return Err("Bad V3000 atom list".into());
                    }
                    t[1] = syms[0].clone();
                    ex.lists.push((i, syms, not))
                } else if crate::query_ext::is_named(&sym) {
                    ex.names.push((i, sym.clone()));
                    t[1] = "C".into()
                } else if let Some(g) = generic_of(&sym) {
                    ex.generic.push((i, g));
                    t[1] = "C".into()
                } else if sym == "R#" {
                    t[1] = "C".into();
                    ex.rgp_atoms.push(i);
                    if let Some(r) = kv(&t, "RGROUPS").map(|v| v3_items(&v)).transpose()? {
                        if let Some(&r) = r.first() {
                            ex.rgp.push((i, r.clamp(1, 32) as u16))
                        }
                    }
                }
                let num = |k: &str| kv(&t, k).and_then(|v| v.parse::<i32>().ok());
                if let Some(v) = num("SUBST") {
                    ex.sub.push((i, v))
                }
                if num("UNSAT").is_some_and(|v| v > 0) {
                    ex.uns.push(i)
                }
                if let Some(v) = num("RBCNT") {
                    ex.rbc.push((i, v))
                }
                if let Some(v) = num("HCOUNT") {
                    ex.hcount.push((i, if v < 0 { 0 } else { v.min(9) as u8 }))
                }
                if let Some(v) = num("ATTCHPT") {
                    ex.apo.push((i, v.clamp(-1, 3).unsigned_abs() as u8))
                }
                t.retain(|x| {
                    !["SUBST=", "UNSAT=", "RBCNT=", "HCOUNT=", "RGROUPS=", "ATTCHPT="]
                        .iter()
                        .any(|k| x.starts_with(k))
                });
                out.push(format!("M  V30 {}", t.join(" ")))
            }
            "BOND" if t.len() >= 4 => {
                let k = bond;
                bond += 1;
                let ty: usize = t[1].parse().map_err(|_| "Bad V3000 bond type")?;
                let topo = kv(&t, "TOPO").and_then(|v| v.parse::<u8>().ok()).unwrap_or(0).min(2);
                if (5..=8).contains(&ty) || topo > 0 {
                    if let Some(q) = query_type(ty) {
                        ex.qbonds.push((k, q, topo));
                        if ty != 4 {
                            t[1] = "1".into();
                            t.retain(|x| !x.starts_with("CFG="))
                        }
                    }
                    t.retain(|x| !x.starts_with("TOPO="))
                }
                out.push(format!("M  V30 {}", t.join(" ")))
            }
            "SGROUP" if t.len() >= 2 && t[1] != "SUP" && t[1] != "DAT" => {
                let items = |k: &str| -> Result<Vec<usize>> {
                    Ok(kv(&t, k)
                        .map(|v| v3_items(&v))
                        .transpose()?
                        .unwrap_or_default()
                        .into_iter()
                        .filter_map(|a| a.checked_sub(1))
                        .collect())
                };
                let mut sg = SgIn {
                    ty: t[1].clone(),
                    subtype: kv(&t, "SUBTYPE"),
                    atoms: items("ATOMS")?,
                    patoms: items("PATOMS")?,
                    label: kv(&t, "LABEL").map(|v| v.trim_matches('"').replace("\"\"", "\"")).unwrap_or_default(),
                    mult: kv(&t, "MULT").and_then(|v| v.parse::<u16>().ok()),
                    pattern: kv(&t, "CONNECT"),
                    sdi: vec![],
                };
                for x in t.iter().filter_map(|x| x.strip_prefix("BRKXYZ=")) {
                    let v: Vec<f32> = x
                        .trim_matches(|c| c == '(' || c == ')')
                        .split_whitespace()
                        .skip(1)
                        .filter_map(|v| v.parse().ok())
                        .collect();
                    if v.len() >= 6 {
                        sg.sdi.push([vec2(v[0], -v[1]) * 32., vec2(v[3], -v[4]) * 32.])
                    }
                }
                if sg.ty == "MUL" && sg.label.is_empty() {
                    sg.label = sg.mult.unwrap_or(2).to_string()
                }
                ex.sgroups.push(sg)
            }
            "COLLECTION" => {
                let name = t.first().cloned().unwrap_or_default();
                let atoms = kv(&t, "ATOMS").map(|v| v3_items(&v)).transpose()?.unwrap_or_default();
                let group = if name == "MDLV30/STEABS" {
                    Some(StereoGroup::Abs)
                } else if let Some(n) = name.strip_prefix("MDLV30/STEREL") {
                    n.parse::<u8>().ok().map(|n| StereoGroup::Or(n.clamp(1, 99)))
                } else if let Some(n) = name.strip_prefix("MDLV30/STERAC") {
                    n.parse::<u8>().ok().map(|n| StereoGroup::And(n.clamp(1, 99)))
                } else {
                    None
                };
                if let Some(g) = group {
                    for a in atoms {
                        if a >= 1 {
                            ex.groups.push((a - 1, g))
                        }
                    }
                }
            }
            _ => out.push(l),
        }
    }
    Ok((out.join("\n") + "\n", ex))
}

fn apply(d: &mut Doc, ex: &Extras) -> Result<()> {
    let n = d.atoms.len();
    let check = |i: usize| if i < n { Ok(i) } else { Err("Query atom index out of range".to_string()) };
    fn q(a: &mut Atom) -> &mut AtomQuery {
        a.query.get_or_insert_with(Default::default)
    }
    for (i, syms, not) in &ex.lists {
        let a = &mut d.atoms[check(*i)?];
        a.e = syms[0].clone();
        let q = q(a);
        q.list = syms.iter().take(16).cloned().collect();
        q.not = *not;
        q.generic = Generic::Element
    }
    for &(i, g) in &ex.generic {
        q(&mut d.atoms[check(i)?]).generic = g
    }
    for (i, name) in &ex.names {
        q(&mut d.atoms[check(*i)?]).name = name.clone()
    }
    for &(i, lo, hi) in &ex.links {
        d.atoms[check(i)?].link = Some((lo, hi.max(lo)))
    }
    for &i in &ex.rgp_atoms {
        let r = ex.rgp.iter().find(|x| x.0 == i).map_or(1, |x| x.1);
        d.atoms[check(i)?].e = format!("R{r}")
    }
    let ring_bonds = |d: &Doc, i: usize| {
        let t = Target::new(d);
        t.adj[i].iter().filter(|x| t.ring_bond[x.1]).count() as u8
    };
    for &(i, v) in &ex.sub {
        let i = check(i)?;
        match v {
            -2 => d.atoms[i].free_sites = Some(0),
            -1 => q(&mut d.atoms[i]).substituents = Some(Count::Exactly(0)),
            v if v > 0 => q(&mut d.atoms[i]).substituents = Some(Count::Exactly(v.min(12) as u8)),
            _ => {}
        }
    }
    for &i in &ex.uns {
        q(&mut d.atoms[check(i)?]).unsaturated = Some(true)
    }
    for &(i, v) in &ex.rbc {
        let i = check(i)?;
        let r = match v {
            -1 => Some(RingQ::Chain),
            -2 => Some(RingQ::Bonds(ring_bonds(d, i))),
            v if v > 0 => Some(RingQ::Bonds(v.min(12) as u8)),
            _ => None,
        };
        if r.is_some() {
            q(&mut d.atoms[i]).ring = r
        }
    }
    for &(i, h) in &ex.hcount {
        q(&mut d.atoms[check(i)?]).hydrogens = Some(h.min(9))
    }
    for a in &mut d.atoms {
        if a.query.as_deref().is_some_and(|q| q.is_empty()) {
            a.query = None
        }
    }
    for &(k, t, topo) in &ex.qbonds {
        let b = d.bonds.get_mut(k).ok_or("Query bond index out of range")?;
        b.2 = encode(t, topo)
    }
    for &(i, g) in ex.groups.iter().filter(|g| g.1.valid()) {
        d.atoms[check(i)?].stereo_group = Some(g)
    }
    for &(i, rank) in &ex.apo {
        let i = check(i)?;
        let ranks: &[u8] = match rank {
            3 => &[1, 2],
            2 => &[2],
            _ => &[1],
        };
        for &r in ranks {
            let k = crate::symbols::attach(d, i, crate::symbols::SymKind::Diamond, None);
            d.symbols[k].n = r
        }
    }
    for sg in &ex.sgroups {
        let mult = sg.mult.or_else(|| sg.label.parse::<f32>().ok().map(|v| v as u16));
        let Some(usage) = Usage::from_mdl(&sg.ty, sg.subtype.as_deref(), mult) else {
            continue;
        };
        let mut atoms: Vec<usize> = if sg.ty == "MUL" && !sg.patoms.is_empty() {
            sg.patoms.clone()
        } else {
            sg.atoms.clone()
        };
        atoms.retain(|&i| i < n);
        atoms.sort_unstable();
        atoms.dedup();
        if atoms.is_empty() {
            continue;
        }
        let mut lo = V::splat(f32::INFINITY);
        let mut hi = -lo;
        for line in &sg.sdi {
            for p in line {
                lo = lo.min(*p);
                hi = hi.max(*p)
            }
        }
        let mut f = Figure::new(FigureKind::Brackets, lo, hi, Pen::default());
        if sg.sdi.len() < 2 || brackets::contents(d, &f) != atoms {
            let k = brackets::bracket_for(d, &atoms);
            f = d.figures.remove(k)
        }
        brackets::set_data(
            &mut f,
            BracketData {
                usage,
                pattern: RepeatPattern::from_mdl(sg.pattern.as_deref().unwrap_or("HT")),
                ..Default::default()
            },
        );
        if matches!(usage, Usage::Sru | Usage::Generic) && !sg.label.is_empty() {
            f.label = sg.label.clone()
        }
        d.figures.push(f)
    }
    // Preferences ▸ stereo flags ▸ show flags when opening MDL files (R4-3).
    if ex.chiral && d.stereo_flags.is_empty() && crate::prefs::lookup(|p| p.mdl_show_flags) {
        // Show the chiral flag as an Absolute flag on each stereo structure.
        for g in d.groups() {
            let wedged = d
                .bonds
                .iter()
                .any(|b| g.contains(&b.0) && matches!(b.2, 4 | 5 | 15 | 16));
            if !wedged {
                continue;
            }
            let mut hi = V::splat(f32::NEG_INFINITY);
            for &i in &g {
                hi = hi.max(d.atoms[i].p)
            }
            let anchor = *g
                .iter()
                .max_by(|&&a, &&b| {
                    let s = |i: usize| d.atoms[i].p.x + d.atoms[i].p.y;
                    s(a).total_cmp(&s(b))
                })
                .unwrap();
            d.stereo_flags.push(StereoFlag {
                kind: FlagKind::Absolute,
                atom: anchor,
                offset: hi + vec2(10., 24.) - d.atoms[anchor].p,
            })
        }
    }
    Ok(())
}

/// Reads an RGfile: the root structure and one alternative group box per
/// R-group, laid out to the right of the root.
fn read_rgfile(s: &str) -> Result<Doc> {
    let lines: Vec<&str> = s.lines().collect();
    let mut k = 0;
    let mut header = vec![];
    let mut root: Option<Doc> = None;
    let mut groups: Vec<(u16, Vec<Doc>)> = vec![];
    let mut logic = vec![];
    let block = |k: &mut usize| -> Result<String> {
        let mut out = String::new();
        *k += 1;
        while *k < lines.len() && !lines[*k].starts_with("$END CTAB") {
            out += lines[*k];
            out.push('\n');
            *k += 1
        }
        if *k >= lines.len() {
            return Err("Unclosed $CTAB".into());
        }
        Ok(out)
    };
    let mut current: Option<usize> = None;
    while k < lines.len() {
        let l = lines[k];
        if l.starts_with("$HDR") {
            header = lines.get(k + 1..k + 4).ok_or("Bad $HDR")?.to_vec();
            k += 4
        } else if l.starts_with("$CTAB") {
            let body = block(&mut k)?;
            match current {
                None if root.is_none() => {
                    let text = format!("{}\n{}\n{}\n{body}", header.first().unwrap_or(&""), header.get(1).unwrap_or(&""), header.get(2).unwrap_or(&""));
                    let (t, ex) = scan_v2000(&text)?;
                    logic = ex.logic.clone();
                    let mut d = Doc::parse(&t, "mol")?;
                    apply(&mut d, &ex)?;
                    root = Some(d)
                }
                Some(g) => {
                    let part = parse_any(&format!("\n\n\n{body}"))?;
                    groups[g].1.push(part)
                }
                None => return Err("Unexpected $CTAB".into()),
            }
        } else if l.starts_with("$RGP") {
            let r: u16 = lines.get(k + 1).and_then(|x| x.trim().parse().ok()).ok_or("Bad $RGP")?;
            groups.push((r.clamp(1, 32), vec![]));
            current = Some(groups.len() - 1);
            k += 1
        } else if l.starts_with("$END RGP") {
            current = None
        }
        k += 1
    }
    let mut d = root.ok_or("RGfile without a root structure")?;
    let (_, hi) = d.bounds();
    let x0 = if d.atoms.is_empty() { 0. } else { hi.x + 80. };
    let mut y = d.bounds().0.y;
    for (r, parts) in groups {
        let mut x = x0 + 24.;
        let top = y;
        let mut bottom = y + 60.;
        for part in parts {
            let (lo, phi) = part.bounds();
            let delta = vec2(x, y + 40.) - lo;
            merge(&mut d, &part, delta);
            x += phi.x - lo.x + 48.;
            bottom = bottom.max(y + 40. + phi.y - lo.y + 24.)
        }
        let mut f = Figure::new(FigureKind::Rectangle, vec2(x0, top), vec2(x.max(x0 + 120.), bottom), Pen::default());
        let mut g = logic.iter().find(|g| g.number == r).cloned().unwrap_or_default();
        g.number = r;
        f.semantic = Some(Box::new(Semantic::AltGroup(g)));
        d.figures.push(f);
        y = bottom + 30.
    }
    d.validate()
}
/// Appends `part` to `d`, moved by `delta`.
fn merge(d: &mut Doc, part: &Doc, delta: V) {
    let offset = d.atoms.len();
    for a in &part.atoms {
        let mut a = a.clone();
        a.p += delta;
        d.atoms.push(a)
    }
    for (k, &Bond(a, b, kind)) in part.bonds.iter().enumerate() {
        d.bonds.push(Bond(a + offset, b + offset, kind));
        if part.meta(k) != BondMeta::default() {
            let n = d.bonds.len() - 1;
            *d.meta_mut(n) = part.meta(k)
        }
    }
    for s in &part.symbols {
        let mut s = *s;
        s.atom += offset;
        d.symbols.push(s)
    }
}

/// CDXML text objects reading exactly Absolute / Racemic / Relative next to
/// a structure become that structure's stereo flag.
pub fn adopt_flag_captions(d: &mut Doc) {
    let reach = 3. * d.bond_length().max(L);
    let mut k = 0;
    while k < d.notes.len() {
        let note = &d.notes[k];
        let kind = FlagKind::from_name(note.1.trim());
        let at = note.0;
        match (kind, d.near(at, reach)) {
            (Some(kind), Some(i)) if crate::enhanced::flag_of(d, i).is_none() => {
                d.stereo_flags.push(StereoFlag {
                    kind,
                    atom: i,
                    offset: at - d.atoms[i].p,
                });
                d.notes.remove(k);
            }
            _ => k += 1,
        }
    }
}
