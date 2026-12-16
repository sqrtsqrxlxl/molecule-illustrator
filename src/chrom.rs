//! Shared parts of the chromatography objects (R4-7): TLC spot and gel band
//! styles, custom spot images, the right-click entries for TLC and gel plates
//! and their small dialogs (Set Rf, Set Size, Add Bands, Set Range).
use crate::{
    editor::Editor,
    figures::Pen,
    gel::{GelFlag, Units},
    menus::{Act, Item, PlateFlag},
    model::Doc,
    render::Mark,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};

/// How a TLC spot or a gel band is drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpotStyle {
    #[default]
    Filled,
    Hollow,
    Dashed,
    Bold,
    Doubled,
    HollowDoubled,
}
impl SpotStyle {
    pub const ALL: [Self; 6] = [
        Self::Filled,
        Self::Hollow,
        Self::Dashed,
        Self::Bold,
        Self::Doubled,
        Self::HollowDoubled,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Self::Filled => "Filled",
            Self::Hollow => "Hollow",
            Self::Dashed => "Dashed",
            Self::Bold => "Bold",
            Self::Doubled => "Doubled",
            Self::HollowDoubled => "Hollow Doubled",
        }
    }
    /// Attribute value in CDXML.
    pub fn key(self) -> &'static str {
        match self {
            Self::HollowDoubled => "HollowDoubled",
            s => s.name(),
        }
    }
    pub fn from_key(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|k| k.key() == s)
    }
}

pub fn pen(rgb: [u8; 3], width: f32) -> Pen {
    Pen {
        width,
        rgb,
        phases: false,
        ..Pen::default()
    }
}
/// Closed outline: an ellipse (spots) or a rectangle (bands).
pub fn outline(c: V, rx: f32, ry: f32, rect: bool) -> Vec<V> {
    if rect {
        let (a, b) = (c - vec2(rx, ry), c + vec2(rx, ry));
        return vec![a, vec2(b.x, a.y), b, vec2(a.x, b.y), a];
    }
    (0..=40)
        .map(|i| {
            let t = std::f32::consts::TAU * i as f32 / 40.;
            c + vec2(rx * t.cos(), ry * t.sin())
        })
        .collect()
}
type V = Vec2;
/// Gap between the two rings of a doubled spot or band.
pub const DOUBLE_GAP: f32 = 2.5;
/// Marks of one spot (ellipse) or band (rectangle) in the given style.
pub fn blob(c: V, rx: f32, ry: f32, rect: bool, style: SpotStyle, rgb: [u8; 3]) -> Vec<Mark> {
    let shape = |grow: f32| outline(c, rx + grow, ry + grow, rect);
    let mut line = pen(rgb, 1.);
    let mut fill = pen(rgb, 0.8);
    fill.filled = true;
    fill.fill = rgb;
    fill.opacity = 70;
    match style {
        SpotStyle::Filled => vec![Mark::Path(shape(0.), fill)],
        SpotStyle::Hollow => vec![Mark::Path(shape(0.), line)],
        SpotStyle::Dashed => {
            line.dashed = true;
            vec![Mark::Path(shape(0.), line)]
        }
        SpotStyle::Bold => {
            line.width = 2.4;
            vec![Mark::Path(shape(0.), line)]
        }
        SpotStyle::Doubled => vec![Mark::Path(shape(0.), fill), Mark::Path(shape(DOUBLE_GAP), line)],
        SpotStyle::HollowDoubled => vec![
            Mark::Path(shape(0.), line),
            Mark::Path(shape(DOUBLE_GAP), line),
        ],
    }
}

/// Largest side of a stored custom spot image, in pixels.
pub const MAX_IMAGE: u32 = 24;
/// A custom spot or band picture, reduced to at most 24×24 RGBA pixels and
/// stored as hex so `.bond` and CDXML files stay plain text.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SpotImage {
    pub w: u16,
    pub h: u16,
    pub rgba: String,
}
impl SpotImage {
    /// Decodes a PNG (or BMP, TIFF, JPEG) and shrinks it to fit 24×24.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        let img = image::load_from_memory(bytes)
            .map_err(|e| format!("Unreadable image: {e}"))?
            .to_rgba8();
        let (w, h) = img.dimensions();
        if w == 0 || h == 0 {
            return Err("Empty image".into());
        }
        let k = (MAX_IMAGE as f32 / w.max(h) as f32).min(1.);
        let (nw, nh) = (
            ((w as f32 * k).round() as u32).clamp(1, MAX_IMAGE),
            ((h as f32 * k).round() as u32).clamp(1, MAX_IMAGE),
        );
        let small = image::imageops::resize(&img, nw, nh, image::imageops::FilterType::Triangle);
        let rgba = small.as_raw().iter().map(|b| format!("{b:02x}")).collect();
        Ok(Self {
            w: nw as u16,
            h: nh as u16,
            rgba,
        })
    }
    pub fn valid(&self) -> bool {
        (1..=MAX_IMAGE as u16).contains(&self.w)
            && (1..=MAX_IMAGE as u16).contains(&self.h)
            && self.rgba.len() == self.w as usize * self.h as usize * 8
            && self.rgba.bytes().all(|b| b.is_ascii_hexdigit())
    }
    fn px(&self, x: usize, y: usize) -> [u8; 4] {
        let i = (y * self.w as usize + x) * 8;
        let byte = |k: usize| u8::from_str_radix(&self.rgba[i + 2 * k..i + 2 * k + 2], 16).unwrap_or(0);
        [byte(0), byte(1), byte(2), byte(3)]
    }
    /// The picture fitted into the 2rx × 2ry box around `c`, as filled cells
    /// (runs of equal pixels merged), so every exporter draws it.
    pub fn marks(&self, c: V, rx: f32, ry: f32) -> Vec<Mark> {
        if !self.valid() {
            return vec![];
        }
        let (w, h) = (self.w as usize, self.h as usize);
        let s = (2. * rx / w as f32).min(2. * ry / h as f32);
        let o = c - vec2(w as f32, h as f32) * s * 0.5;
        let mut out = vec![];
        for y in 0..h {
            let mut x = 0;
            while x < w {
                let px = self.px(x, y);
                let mut end = x + 1;
                while end < w && self.px(end, y) == px {
                    end += 1
                }
                if px[3] >= 16 {
                    let mut cell = pen([px[0], px[1], px[2]], 0.);
                    cell.filled = true;
                    cell.outline = false;
                    cell.fill = [px[0], px[1], px[2]];
                    cell.opacity = ((px[3] as f32 / 2.55).round() as u8).min(100);
                    let (a, b) = (o + vec2(x as f32, y as f32) * s, o + vec2(end as f32, y as f32 + 1.) * s);
                    out.push(Mark::Path(vec![a, vec2(b.x, a.y), b, vec2(a.x, b.y), a], cell));
                }
                x = end
            }
        }
        out
    }
    /// "w h hex" for a private CDXML attribute.
    pub fn attr(&self) -> String {
        format!("{} {} {}", self.w, self.h, self.rgba)
    }
    pub fn from_attr(s: &str) -> Option<Self> {
        let mut it = s.split_whitespace();
        let img = Self {
            w: it.next()?.parse().ok()?,
            h: it.next()?.parse().ok()?,
            rgba: it.next()?.to_string(),
        };
        img.valid().then_some(img)
    }
}

/// Object colour from a CDXML `color` index (0 black, 1 white, then the table).
pub fn read_color(n: roxmltree::Node, table: &[[u8; 3]]) -> Option<[u8; 3]> {
    let k: usize = n.attribute("color")?.parse().ok()?;
    match k {
        0 => Some([0, 0, 0]),
        1 => Some([255, 255, 255]),
        k => table.get(k - 2).copied(),
    }
}
pub fn yes(v: bool) -> &'static str {
    if v {
        "yes"
    } else {
        "no"
    }
}

/// Spot and band colours offered in the context menu (plus the document palette).
pub const COLORS: [(&str, [u8; 3]); 7] = [
    ("Black", [0, 0, 0]),
    ("Red", [200, 30, 30]),
    ("Blue", [20, 80, 200]),
    ("Green", [20, 140, 60]),
    ("Orange", [230, 120, 0]),
    ("Purple", [120, 50, 160]),
    ("Gray", [120, 120, 120]),
];

/// The chromatography item under a point. Gels are drawn above TLC plates,
/// so their bands and bodies are found first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum At {
    Band(usize, usize, usize),
    Spot(usize, usize, usize),
    Gel(usize),
    Plate(usize),
}
pub fn at(d: &Doc, q: V) -> Option<At> {
    if let Some((g, l, b)) = d.gel_band_at(q) {
        return Some(At::Band(g, l, b));
    }
    if let Some((k, l, s)) = d.plate_spot_at(q) {
        return Some(At::Spot(k, l, s));
    }
    if let Some(g) = d.gel_at(q) {
        return Some(At::Gel(g));
    }
    d.plate_at(q).map(At::Plate)
}
/// True when a TLC plate or gel lies under the point (context menu staleness).
pub fn under(d: &Doc, q: V) -> bool {
    at(d, q).is_some()
}

/// Context actions on TLC and gel plates (R4-7). Each carries no indices:
/// the object is found again under the clicked point when it runs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChromAct {
    /// Style of the spot or band under the point.
    Style(SpotStyle),
    /// Style of every spot or band of the plate under the point.
    AllStyle(SpotStyle),
    /// Colour of the spot or band (None: the plate's default colour).
    Color(Option<[u8; 3]>),
    SetRf,
    SetSize,
    CustomImage,
    RemoveImage,
    DeleteItem,
    PlateTicks,
    PlateTransparent,
    GelFlag(GelFlag),
    GelUnits(Units),
    SetRange,
    AddBands,
    GelAddLane,
    GelDuplicateLane,
    GelDeleteLane,
    DeleteGel,
    BandShowSize,
}
/// Open dialog: the point it was opened on and the value being edited.
#[derive(Clone, Debug, PartialEq)]
pub enum Dialog {
    SetRf { p: V, value: f32 },
    SetSize { p: V, value: f32 },
    AddBands { p: V, text: String },
    SetRange { p: V, lo: f32, hi: f32 },
}

fn act(text: impl Into<String>, a: ChromAct, p: V) -> Item {
    Item::Act {
        text: text.into(),
        act: Act::Chrom(p, a),
        on: None,
        enabled: true,
    }
}
fn check(text: impl Into<String>, a: ChromAct, p: V, on: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: Act::Chrom(p, a),
        on: Some(on),
        enabled: true,
    }
}
fn enabled(text: impl Into<String>, a: Act, ok: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: a,
        on: None,
        enabled: ok,
    }
}
fn styles(p: V, current: Option<SpotStyle>, all: bool) -> Vec<Item> {
    SpotStyle::ALL
        .into_iter()
        .map(|s| match current {
            Some(c) if !all => check(s.name(), ChromAct::Style(s), p, c == s),
            _ => act(s.name(), if all { ChromAct::AllStyle(s) } else { ChromAct::Style(s) }, p),
        })
        .collect()
}
fn color_menu(d: &Doc, p: V, current: Option<[u8; 3]>) -> Item {
    let mut v = vec![check("Plate Color", ChromAct::Color(None), p, current.is_none())];
    for (name, rgb) in COLORS {
        v.push(check(name, ChromAct::Color(Some(rgb)), p, current == Some(rgb)));
    }
    for (i, &rgb) in d.palette.iter().enumerate() {
        if !COLORS.iter().any(|c| c.1 == rgb) {
            v.push(check(format!("Custom {}", i + 1), ChromAct::Color(Some(rgb)), p, current == Some(rgb)));
        }
    }
    Item::Sub("Colors", v, true)
}

/// Right-click menu for a TLC plate, spot, gel or band at `p`.
pub fn context_items(e: &Editor, p: V) -> Vec<Item> {
    let d = &e.doc;
    let mut v = vec![];
    match at(d, p) {
        Some(At::Spot(k, l, s)) => {
            let spot = &d.plates[k].lanes[l].spots[s];
            v.push(Item::Act {
                text: "Show Rf".into(),
                act: Act::PlateFlag(p, PlateFlag::Rf),
                on: Some(d.plates[k].rf_labels),
                enabled: true,
            });
            v.push(act("Set Rf…", ChromAct::SetRf, p));
            v.push(act("Delete Spot", ChromAct::DeleteItem, p));
            v.push(act("Set Custom Spot…", ChromAct::CustomImage, p));
            v.push(enabled("Remove Custom Spot", Act::Chrom(p, ChromAct::RemoveImage), spot.image.is_some()));
            v.push(Item::Sep);
            v.extend(styles(p, Some(spot.style), false));
            v.push(color_menu(d, p, spot.color));
            v.push(Item::Sep);
            v.extend(plate_items(d, k, p));
        }
        Some(At::Plate(k)) => v.extend(plate_items(d, k, p)),
        Some(At::Band(g, l, b)) => {
            let band = &d.gels[g].lanes[l].bands[b];
            v.push(check("Show Size", ChromAct::BandShowSize, p, band.show_size));
            v.push(act("Set Size…", ChromAct::SetSize, p));
            v.push(act("Delete Band", ChromAct::DeleteItem, p));
            v.push(act("Set Custom Band…", ChromAct::CustomImage, p));
            v.push(enabled("Remove Custom Band", Act::Chrom(p, ChromAct::RemoveImage), band.image.is_some()));
            v.push(Item::Sep);
            v.extend(styles(p, Some(band.style), false));
            v.push(color_menu(d, p, band.color));
            v.push(Item::Sep);
            v.extend(gel_items(d, g, p));
        }
        Some(At::Gel(g)) => v.extend(gel_items(d, g, p)),
        None => {}
    }
    v
}
fn plate_items(d: &Doc, k: usize, p: V) -> Vec<Item> {
    let pl = &d.plates[k];
    let flag = |text: &str, f: PlateFlag, on: bool| Item::Act {
        text: text.into(),
        act: Act::PlateFlag(p, f),
        on: Some(on),
        enabled: true,
    };
    vec![
        enabled("Add Lane", Act::PlateAddLane(p), pl.lanes.len() < 64),
        enabled("Duplicate Lane", Act::PlateDuplicateLane(p), pl.lanes.len() < 64),
        enabled("Delete Lane", Act::PlateDeleteLane(p), pl.lanes.len() > 1),
        enabled("Add Spot", Act::PlateAddSpot(p), true),
        Item::Sep,
        flag("Show Rf", PlateFlag::Rf, pl.rf_labels),
        flag("Show Origin", PlateFlag::Origin, pl.origin_line),
        flag("Show Solvent Front", PlateFlag::Front, pl.front_line),
        flag("Show Borders", PlateFlag::Borders, pl.border),
        check("Show Side Ticks", ChromAct::PlateTicks, p, pl.ticks),
        check("Transparent", ChromAct::PlateTransparent, p, pl.transparent),
        Item::Sub("TLC Spots", styles(p, None, true), true),
        Item::Sep,
        enabled("Plate Editor…", Act::PlateEditor(p), true),
        enabled("Delete Spot or Plate", Act::PlateDelete(p), true),
    ]
}
fn gel_items(d: &Doc, g: usize, p: V) -> Vec<Item> {
    let gel = &d.gels[g];
    let n = gel.lanes.len();
    vec![
        check("Show Borders", ChromAct::GelFlag(GelFlag::Borders), p, gel.border),
        check("Show Scale", ChromAct::GelFlag(GelFlag::Scale), p, gel.show_scale),
        check("Show Lane Labels", ChromAct::GelFlag(GelFlag::LaneLabels), p, gel.lane_labels),
        check("Transparent", ChromAct::GelFlag(GelFlag::Transparent), p, gel.transparent),
        act("Set Range…", ChromAct::SetRange, p),
        Item::Sub(
            "Units",
            Units::ALL
                .into_iter()
                .map(|u| check(u.name(), ChromAct::GelUnits(u), p, gel.units == u))
                .collect(),
            true,
        ),
        Item::Sub("Gel Bands", styles(p, None, true), true),
        Item::Sep,
        act("Add Bands…", ChromAct::AddBands, p),
        enabled("Add Lane", Act::Chrom(p, ChromAct::GelAddLane), n < 64),
        enabled("Duplicate Lane", Act::Chrom(p, ChromAct::GelDuplicateLane), n < 64),
        enabled("Delete Lane", Act::Chrom(p, ChromAct::GelDeleteLane), n > 1),
        Item::Sep,
        act("Delete Gel", ChromAct::DeleteGel, p),
    ]
}

impl Editor {
    /// Runs a chromatography context action at `p`.
    pub fn chrom_act(&mut self, p: V, a: ChromAct) {
        let Some(hit) = at(&self.doc, p) else { return };
        let mut d = self.doc.clone();
        let name = match (a, hit) {
            (ChromAct::SetRf, At::Spot(k, l, s)) => {
                return self.open_chrom_dialog(Dialog::SetRf {
                    p,
                    value: d.plates[k].lanes[l].spots[s].rf,
                })
            }
            (ChromAct::SetSize, At::Band(g, l, b)) => {
                let gel = &d.gels[g];
                return self.open_chrom_dialog(Dialog::SetSize {
                    p,
                    value: gel.value_of(gel.lanes[l].bands[b].t),
                });
            }
            (ChromAct::AddBands, At::Band(..) | At::Gel(_)) => {
                return self.open_chrom_dialog(Dialog::AddBands { p, text: String::new() })
            }
            (ChromAct::SetRange, At::Band(g, ..) | At::Gel(g)) => {
                let (lo, hi) = d.gels[g].range();
                return self.open_chrom_dialog(Dialog::SetRange { p, lo, hi });
            }
            (ChromAct::CustomImage, At::Spot(..) | At::Band(..)) => {
                let Some(path) = crate::docstyle::dialog()
                    .add_filter("Image", &["png", "bmp", "jpg", "jpeg", "tif", "tiff"])
                    .pick_file()
                else {
                    return;
                };
                match std::fs::read(&path).map_err(|e| e.to_string()).and_then(|b| SpotImage::from_bytes(&b)) {
                    Ok(img) => return self.set_item_image(p, Some(img)),
                    Err(e) => {
                        self.error = Some(e);
                        return;
                    }
                }
            }
            (ChromAct::RemoveImage, _) => return self.set_item_image(p, None),
            (ChromAct::Style(s), At::Spot(k, l, i)) => {
                d.plates[k].lanes[l].spots[i].style = s;
                "Spot Style"
            }
            (ChromAct::Style(s), At::Band(g, l, b)) => {
                d.gels[g].lanes[l].bands[b].style = s;
                "Band Style"
            }
            (ChromAct::AllStyle(s), At::Spot(k, ..) | At::Plate(k)) => {
                for spot in d.plates[k].lanes.iter_mut().flat_map(|l| &mut l.spots) {
                    spot.style = s
                }
                "Spot Style"
            }
            (ChromAct::AllStyle(s), At::Band(g, ..) | At::Gel(g)) => {
                for band in d.gels[g].lanes.iter_mut().flat_map(|l| &mut l.bands) {
                    band.style = s
                }
                "Band Style"
            }
            (ChromAct::Color(c), At::Spot(k, l, i)) => {
                d.plates[k].lanes[l].spots[i].color = c;
                "Spot Color"
            }
            (ChromAct::Color(c), At::Band(g, l, b)) => {
                d.gels[g].lanes[l].bands[b].color = c;
                "Band Color"
            }
            (ChromAct::DeleteItem, At::Spot(..) | At::Band(..)) => {
                d.erase_plate_item(p);
                "Delete Plate Item"
            }
            (ChromAct::PlateTicks, At::Spot(k, ..) | At::Plate(k)) => {
                d.plates[k].ticks ^= true;
                "Plate Display"
            }
            (ChromAct::PlateTransparent, At::Spot(k, ..) | At::Plate(k)) => {
                d.plates[k].transparent ^= true;
                "Plate Display"
            }
            (ChromAct::BandShowSize, At::Band(g, l, b)) => {
                d.gels[g].lanes[l].bands[b].show_size ^= true;
                "Band Display"
            }
            (a, At::Band(g, ..) | At::Gel(g)) => {
                let gel = &mut d.gels[g];
                let lane = gel.lane_at(p.x);
                match a {
                    ChromAct::GelFlag(f) => {
                        let v = match f {
                            GelFlag::Borders => &mut gel.border,
                            GelFlag::Scale => &mut gel.show_scale,
                            GelFlag::LaneLabels => &mut gel.lane_labels,
                            GelFlag::Transparent => &mut gel.transparent,
                        };
                        *v ^= true;
                        "Gel Display"
                    }
                    ChromAct::GelUnits(u) => {
                        gel.units = u;
                        "Gel Units"
                    }
                    ChromAct::GelAddLane => {
                        gel.add_lane();
                        "Add Lane"
                    }
                    ChromAct::GelDuplicateLane => {
                        gel.duplicate_lane(lane);
                        "Duplicate Lane"
                    }
                    ChromAct::GelDeleteLane => {
                        gel.remove_lane(lane);
                        "Delete Lane"
                    }
                    ChromAct::DeleteGel => {
                        d.gels.remove(g);
                        "Delete Gel"
                    }
                    _ => return,
                }
            }
            _ => return,
        };
        self.cmds.action = Some(name.into());
        self.change(d)
    }
    fn open_chrom_dialog(&mut self, dlg: Dialog) {
        self.tlc.dialog = Some(dlg)
    }
    /// Sets or removes the custom picture of the spot or band at `p`.
    pub fn set_item_image(&mut self, p: V, img: Option<SpotImage>) {
        let mut d = self.doc.clone();
        match at(&d, p) {
            Some(At::Spot(k, l, s)) => d.plates[k].lanes[l].spots[s].image = img,
            Some(At::Band(g, l, b)) => d.gels[g].lanes[l].bands[b].image = img,
            _ => return,
        }
        self.cmds.action = Some("Custom Spot".into());
        self.change(d)
    }
    /// Set Rf: moves the spot at `p` to the given retention factor.
    pub fn set_rf_at(&mut self, p: V, rf: f32) -> bool {
        let mut d = self.doc.clone();
        let Some(At::Spot(k, l, s)) = at(&d, p) else { return false };
        if !rf.is_finite() {
            return false;
        }
        d.plates[k].lanes[l].spots[s].rf = rf.clamp(0., 1.);
        self.cmds.action = Some("Set Rf".into());
        self.change(d);
        true
    }
    /// Set Size: moves the band at `p` to the size given in the gel's units.
    pub fn set_size_at(&mut self, p: V, value: f32) -> Result<(), String> {
        let mut d = self.doc.clone();
        let Some(At::Band(g, l, b)) = at(&d, p) else { return Err("No band here".into()) };
        let t = d.gels[g].t_of(value).ok_or("Size outside the gel's range")?;
        d.gels[g].lanes[l].bands[b].t = t;
        self.cmds.action = Some("Set Size".into());
        self.change(d);
        Ok(())
    }
    /// Add Bands: space- or comma-separated sizes in the gel's units, added to
    /// the lane under `p`. Returns the number of bands added.
    pub fn add_bands_at(&mut self, p: V, text: &str) -> Result<usize, String> {
        let mut d = self.doc.clone();
        let g = match at(&d, p) {
            Some(At::Band(g, ..) | At::Gel(g)) => g,
            _ => return Err("No gel here".into()),
        };
        let gel = &mut d.gels[g];
        let lane = gel.lane_at(p.x);
        let mut ts = vec![];
        for tok in text.split(|c: char| c.is_whitespace() || c == ',' || c == ';').filter(|s| !s.is_empty()) {
            let v: f32 = tok.parse().map_err(|_| format!("Not a number: {tok}"))?;
            ts.push(gel.t_of(v).ok_or_else(|| format!("{tok} is outside the gel's range"))?);
        }
        if ts.is_empty() {
            return Err("Enter one or more sizes".into());
        }
        if gel.lanes[lane].bands.len() + ts.len() > 64 {
            return Err("A lane holds at most 64 bands".into());
        }
        for t in &ts {
            gel.add_band(lane, *t);
        }
        self.cmds.action = Some("Add Bands".into());
        self.change(d);
        Ok(ts.len())
    }
    /// Set Range: the scale ends in the gel's current units.
    pub fn set_range_at(&mut self, p: V, lo: f32, hi: f32) -> Result<(), String> {
        let mut d = self.doc.clone();
        let g = match at(&d, p) {
            Some(At::Band(g, ..) | At::Gel(g)) => g,
            _ => return Err("No gel here".into()),
        };
        d.gels[g].set_range(lo, hi)?;
        self.cmds.action = Some("Set Range".into());
        self.change(d);
        Ok(())
    }
    /// Draws the open Set Rf / Set Size / Add Bands / Set Range dialog.
    pub fn chrom_dialog_ui(&mut self, ctx: &Context) {
        let Some(mut dlg) = self.tlc.dialog.take() else { return };
        let title = match dlg {
            Dialog::SetRf { .. } => "Set Rf",
            Dialog::SetSize { .. } => "Set Size",
            Dialog::AddBands { .. } => "Add Bands",
            Dialog::SetRange { .. } => "Set Range",
        };
        let units = match &dlg {
            Dialog::SetSize { p, .. } | Dialog::AddBands { p, .. } | Dialog::SetRange { p, .. } => {
                match at(&self.doc, *p) {
                    Some(At::Band(g, ..) | At::Gel(g)) => self.doc.gels[g].units.name(),
                    _ => "",
                }
            }
            Dialog::SetRf { .. } => "",
        };
        let (mut ok, mut cancel) = (false, false);
        Window::new(title)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                match &mut dlg {
                    Dialog::SetRf { value, .. } => {
                        ui.horizontal(|ui| {
                            ui.label("Rf");
                            ui.add(DragValue::new(value).range(0. ..=1.).speed(0.005).fixed_decimals(2));
                        });
                    }
                    Dialog::SetSize { value, .. } => {
                        ui.horizontal(|ui| {
                            ui.label(format!("Size ({units})"));
                            ui.add(DragValue::new(value).speed(0.1));
                        });
                    }
                    Dialog::AddBands { text, .. } => {
                        ui.label(format!("Sizes ({units}), separated by spaces"));
                        ui.add(TextEdit::singleline(text).char_limit(400).hint_text("e.g. 10 50 100"));
                    }
                    Dialog::SetRange { lo, hi, .. } => {
                        ui.label(format!("Scale range ({units})"));
                        ui.horizontal(|ui| {
                            ui.add(DragValue::new(lo).speed(0.1).prefix("From "));
                            ui.add(DragValue::new(hi).speed(0.1).prefix("To "));
                        });
                    }
                }
                ui.horizontal(|ui| {
                    ok = ui.button("OK").clicked();
                    cancel = ui.button("Cancel").clicked();
                });
            });
        if cancel {
            return;
        }
        if !ok {
            self.tlc.dialog = Some(dlg);
            return;
        }
        let result = match &dlg {
            Dialog::SetRf { p, value } => {
                self.set_rf_at(*p, *value);
                Ok(())
            }
            Dialog::SetSize { p, value } => self.set_size_at(*p, *value),
            Dialog::AddBands { p, text } => self.add_bands_at(*p, text).map(|_| ()),
            Dialog::SetRange { p, lo, hi } => self.set_range_at(*p, *lo, *hi),
        };
        if let Err(e) = result {
            self.status = e;
            self.tlc.dialog = Some(dlg);
        }
    }
}
