//! MDL RDfile (reaction/molecule database exchange) and RGfile (R-group
//! file) support (R4-8).
//!
//! An RDfile holds a list of records, each a reaction (`$RFMT` + RXN block)
//! or a molecule (`$MFMT` + molfile), followed by data fields (`$DTYPE`
//! name, `$DATUM` value). Reading lays the records out one per row, top to
//! bottom, and writes each data field as a caption "NAME: value" under its
//! record. Writing goes the other way: every reaction arrow becomes a
//! reaction record, every structure outside a reaction a molecule record,
//! and each caption line becomes a data field of the nearest record (lines
//! without "NAME: " are written as COMMENT fields). Registry numbers
//! (`$RIREG`, `$REREG`, `$MIREG`, `$MEREG`) travel as captions with those
//! names.
//!
//! RGfiles (`$MDL`) are read by `crate::molquery` into alternative groups;
//! [`rgfile`] writes one for any drawing.
use crate::{
    captions::Caption,
    files::Result,
    model::Doc,
};
use emath::{vec2, Rect, Vec2 as V};

/// At most this many records are read.
pub const MAX_RECORDS: usize = 256;
/// Datum lines are wrapped at this many characters.
const LINE: usize = 80;
/// Registry-number field names written on the record line.
const REGISTRY: [&str; 4] = ["RIREG", "REREG", "MIREG", "MEREG"];

#[derive(Clone, Debug, PartialEq)]
enum Body {
    Reaction(String),
    Molecule(String),
}
#[derive(Clone, Debug, PartialEq)]
struct Record {
    body: Body,
    fields: Vec<(String, String)>,
}

fn is_record_start(l: &str) -> bool {
    l.starts_with("$RFMT") || l.starts_with("$MFMT")
}
fn ends_block(l: &str) -> bool {
    is_record_start(l) || l.starts_with("$DTYPE")
}

fn parse(s: &str) -> Result<Vec<Record>> {
    let lines: Vec<&str> = s.lines().map(|l| l.trim_end_matches('\r')).collect();
    let mut k = lines
        .iter()
        .position(|l| !l.trim().is_empty())
        .ok_or("Empty RDfile")?;
    if !lines[k].starts_with("$RDFILE") {
        return Err("Expected an RDfile ($RDFILE)".into());
    }
    k += 1;
    let mut out: Vec<Record> = vec![];
    while k < lines.len() {
        let l = lines[k];
        if is_record_start(l) {
            if out.len() >= MAX_RECORDS {
                return Err(format!("RDfile exceeds {MAX_RECORDS} records"));
            }
            let reaction = l.starts_with("$RFMT");
            let mut fields = vec![];
            // "$RFMT $RIREG 12" carries a registry number.
            let mut words = l.split_whitespace().skip(1);
            if let (Some(kind), Some(id)) = (words.next(), words.next()) {
                let kind = kind.trim_start_matches('$');
                if REGISTRY.contains(&kind) {
                    fields.push((kind.to_string(), id.to_string()))
                }
            }
            k += 1;
            let start = k;
            while k < lines.len() && !ends_block(lines[k]) {
                k += 1
            }
            let block = lines[start..k].join("\n") + "\n";
            out.push(Record {
                body: if reaction { Body::Reaction(block) } else { Body::Molecule(block) },
                fields,
            });
        } else if let Some(name) = l.strip_prefix("$DTYPE") {
            let name = name.trim().to_string();
            k += 1;
            let mut value = String::new();
            if let Some(first) = lines.get(k).and_then(|l| l.strip_prefix("$DATUM")) {
                let first = first.trim_start();
                k += 1;
                if first.starts_with("$MFMT") {
                    // A structure as the value: its SMILES.
                    let start = k;
                    while k < lines.len() && !lines[k].starts_with("M  END") && !ends_block(lines[k]) {
                        k += 1
                    }
                    let end = (k + 1).min(lines.len());
                    let mol = lines[start..end].join("\n") + "\n";
                    value = Doc::parse(&mol, "mol")
                        .and_then(|d| d.smiles())
                        .unwrap_or_else(|_| "[structure]".into());
                    k = end;
                } else {
                    value.push_str(first);
                    let mut full = first.chars().count() >= LINE - "$DATUM ".len();
                    while k < lines.len() && !lines[k].starts_with('$') {
                        // Full lines continue the value; short ones end a line of it.
                        if !full {
                            value.push(' ')
                        }
                        value.push_str(lines[k]);
                        full = lines[k].chars().count() >= LINE;
                        k += 1
                    }
                }
            }
            match out.last_mut() {
                Some(r) => r.fields.push((name, value.trim_end().to_string())),
                None => return Err("RDfile data field before the first record".into()),
            }
        } else {
            // $DATM, $RIREG lines after the record line, blank lines.
            if let Some(rest) = l.strip_prefix('$') {
                let mut words = rest.split_whitespace();
                if let (Some(kind), Some(id), Some(r)) = (words.next(), words.next(), out.last_mut()) {
                    if REGISTRY.contains(&kind) {
                        r.fields.push((kind.to_string(), id.to_string()))
                    }
                }
            }
            k += 1
        }
    }
    if out.is_empty() {
        return Err("The RDfile has no records".into());
    }
    Ok(out)
}

/// The caption text of one data field (a single line).
fn field_text(name: &str, value: &str) -> String {
    let t = format!("{name}: {value}").replace(['\n', '\r'], " ");
    t.chars().take(crate::captions::LIMIT).collect()
}

/// Reads an RDfile: one row per record, data fields as captions under it.
pub fn read(s: &str) -> Result<Doc> {
    let records = parse(s)?;
    let mut out = Doc::default();
    let style = out.style;
    let mut cursor = 0f32;
    let gap = 2. * crate::model::L;
    let mut atoms = 0;
    for (n, r) in records.iter().enumerate() {
        let d = match &r.body {
            Body::Reaction(t) => Doc::parse(t, "rxn"),
            Body::Molecule(t) => Doc::parse(t, "mol"),
        }
        .map_err(|e| format!("RDfile record {}: {e}", n + 1))?;
        atoms += d.atoms.len();
        if atoms > 5000 {
            return Err("RDfile exceeds 5000 atoms".into());
        }
        let (lo, hi) = d.bounds();
        let top = if n == 0 { 0. } else { cursor + gap };
        let shift = vec2(-lo.x, top - lo.y);
        crate::reaction_builder::append(&mut out, &d, shift);
        let mut y = hi.y + shift.y + 0.6 * crate::model::L;
        for (name, value) in &r.fields {
            let mut c = Caption::plain(V::ZERO, field_text(name, value));
            let rect = c.layout(style).0;
            c.0 += vec2(0., y) - rect.min.to_vec2();
            y += rect.height() + 2.;
            out.notes.push(c);
        }
        cursor = y.max(hi.y + shift.y);
    }
    Ok(out)
}

/// One record to write: its body, its box and the row key used for order.
struct Out {
    body: Body,
    rect: Rect,
    row: f32,
    fields: Vec<(String, String)>,
}

fn rect_of(d: &Doc, groups: &[Vec<usize>]) -> Rect {
    let mut r = Rect::NOTHING;
    for g in groups {
        let (lo, hi) = d.subset(g).bounds();
        r = r.union(Rect::from_min_max(lo.to_pos2(), hi.to_pos2()));
    }
    r
}
fn distance(r: Rect, p: V) -> f32 {
    let dx = (r.min.x - p.x).max(0.).max(p.x - r.max.x);
    let dy = (r.min.y - p.y).max(0.).max(p.y - r.max.y);
    dx.hypot(dy)
}

/// "NAME: value" fields of a caption; other lines become COMMENT fields.
fn caption_fields(text: &str) -> Vec<(String, String)> {
    text.lines()
        .map(str::trim_end)
        .filter(|l| !l.trim().is_empty())
        .map(|l| match l.split_once(": ") {
            Some((k, v)) if !k.is_empty() && !k.starts_with(char::is_whitespace) && !k.contains('$') => {
                (k.to_string(), v.to_string())
            }
            _ => ("COMMENT".to_string(), l.to_string()),
        })
        .collect()
}

fn datum(value: &str) -> String {
    let chars: Vec<char> = format!("$DATUM {value}").chars().collect();
    let mut out = String::new();
    for line in chars.chunks(LINE) {
        out.extend(line);
        out.push('\n')
    }
    out
}

/// "MM/DD/YY HH:MM" (UTC) for the `$DATM` line.
fn timestamp() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as i64;
    let days = secs.div_euclid(86_400);
    let (h, m) = (secs.rem_euclid(86_400) / 3600, secs.rem_euclid(3600) / 60);
    // Civil date from days since 1970-01-01.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!("{month:02}/{day:02}/{:02} {h:02}:{m:02}", year % 100)
}

/// The drawing as an RDfile.
pub fn write(d: &Doc) -> Result<String> {
    crate::files::check_plates(d, "rdf")?;
    let mut records: Vec<Out> = vec![];
    let mut used = vec![false; d.atoms.len()];
    let arrows: Vec<_> = d.arrows.iter().filter(|a| a.2.reaction()).collect();
    for (i, a) in arrows.iter().enumerate() {
        let (groups, left) = d.step_groups(i).map_err(|e| format!("Reaction {}: {e}", i + 1))?;
        if groups.len() > 256 {
            return Err("RXN supports up to 256 components".into());
        }
        let mut text = format!("$RXN\n\n  Bondpaper\n\n{:3}{:3}\n", left, groups.len() - left);
        for g in &groups {
            text += "$MOL\n";
            text += &d.subset(g).to_mol().map_err(|e| format!("Reaction {}: {e}", i + 1))?;
            for &k in g {
                used[k] = true
            }
        }
        let rect = rect_of(d, &groups).union(Rect::from_two_pos(a.0.to_pos2(), a.1.to_pos2()));
        records.push(Out {
            body: Body::Reaction(text),
            rect,
            row: (a.0.y + a.1.y) * 0.5,
            fields: vec![],
        });
    }
    for g in d.groups() {
        if g.iter().any(|&k| used[k]) {
            continue;
        }
        let rect = rect_of(d, std::slice::from_ref(&g));
        records.push(Out {
            body: Body::Molecule(d.subset(&g).to_mol()?),
            rect,
            row: rect.center().y,
            fields: vec![],
        });
    }
    if records.is_empty() {
        return Err("RDfile export needs a structure or a reaction".into());
    }
    // Reading order: rows top to bottom (records within 24 units share a
    // row), left to right within a row.
    records.sort_by(|a, b| a.row.total_cmp(&b.row));
    let mut row = f32::NEG_INFINITY;
    let mut keys = vec![];
    for r in &records {
        if r.row - row > 24. {
            row = r.row
        }
        keys.push((row, r.rect.min.x))
    }
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|&a, &b| keys[a].0.total_cmp(&keys[b].0).then(keys[a].1.total_cmp(&keys[b].1)));
    let mut records: Vec<Out> = {
        let mut slots: Vec<Option<Out>> = records.into_iter().map(Some).collect();
        order.iter().filter_map(|&i| slots[i].take()).collect()
    };
    // Captions: fields of the nearest record, in reading order.
    let mut notes: Vec<(V, &Caption)> = d
        .notes
        .iter()
        .map(|n| (n.layout(d.style).0.center().to_vec2(), n))
        .collect();
    notes.sort_by(|a, b| a.0.y.total_cmp(&b.0.y).then(a.0.x.total_cmp(&b.0.x)));
    for (p, n) in notes {
        let nearest = (0..records.len())
            .min_by(|&a, &b| distance(records[a].rect, p).total_cmp(&distance(records[b].rect, p)))
            .unwrap_or(0);
        records[nearest].fields.extend(caption_fields(&n.1));
    }
    let mut out = format!("$RDFILE 1\n$DATM    {}\n", timestamp());
    for r in records {
        let (tag, ids) = match r.body {
            Body::Reaction(_) => ("$RFMT", ["RIREG", "REREG"]),
            Body::Molecule(_) => ("$MFMT", ["MIREG", "MEREG"]),
        };
        let id = r.fields.iter().position(|f| ids.contains(&f.0.as_str()) && !f.1.contains(char::is_whitespace));
        match id {
            Some(k) => out += &format!("{tag} ${} {}\n", r.fields[k].0, r.fields[k].1),
            None => out += &format!("{tag}\n"),
        }
        match &r.body {
            Body::Reaction(t) | Body::Molecule(t) => out += t,
        }
        for (k, (name, value)) in r.fields.iter().enumerate() {
            if Some(k) == id {
                continue;
            }
            out += &format!("$DTYPE {name}\n");
            out += &datum(value);
        }
    }
    Ok(out)
}

/// The drawing as an RGfile: the molfile writer's RGfile when the drawing
/// has alternative groups, otherwise its molfile in an RGfile wrapper.
pub fn rgfile(d: &Doc) -> Result<String> {
    let mol = d.to_mol()?;
    if mol.starts_with("$MDL") {
        return Ok(mol);
    }
    let lines: Vec<&str> = mol.lines().collect();
    if lines.len() < 4 {
        return Err("Empty molfile".into());
    }
    let mut s = String::from("$MDL  REV  1\n$MOL\n$HDR\n");
    for l in &lines[..3] {
        s += l;
        s.push('\n')
    }
    s += "$END HDR\n$CTAB\n";
    for l in &lines[3..] {
        s += l;
        s.push('\n')
    }
    Ok(s + "$END CTAB\n$END MOL\n")
}

impl crate::editor::Editor {
    /// File ▸ Export entries for RDfile and RGfile (R4-8).
    pub fn rdf_export_items(&mut self, ui: &mut eframe::egui::Ui) {
        for (label, ext) in [("RDfile reaction database (.rdf)", "rdf"), ("RGfile R-groups (.rgf)", "rgf")] {
            if ui.button(label).clicked() {
                ui.close_menu();
                self.save(ext, true);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Doc {
        /// "A + B > C" from the formulas of reaction `i`'s components.
        pub fn sides(&self, i: usize) -> String {
            let (groups, left) = self.step_groups(i).unwrap();
            let f: Vec<String> = groups.iter().map(|g| self.subset(g).summary().0).collect();
            format!("{} > {}", f[..left].join(" + "), f[left..].join(" + "))
        }
    }

    fn rxn(smiles: &str) -> String {
        Doc::from_smiles(smiles).unwrap().to_rxn().unwrap()
    }

    fn three_reactions() -> String {
        let mut s = String::from("$RDFILE 1\n$DATM    12/16/26 09:30\n");
        let long = "x".repeat(150);
        for (i, (smi, yield_)) in [("CCO>>CC=O", "85"), ("CC=O>>CC(=O)O", "92"), ("CC(=O)O.OC>>CC(=O)OC", "71")]
            .iter()
            .enumerate()
        {
            s += &format!("$RFMT $RIREG {}\n", 100 + i);
            s += &rxn(smi);
            s += &format!("$DTYPE RXN:YIELD\n$DATUM {yield_}\n$DTYPE RXN:VARIATION(1):CATALYST(1):NAME\n$DATUM cat {i}\n");
            if i == 2 {
                s += "$DTYPE NOTE\n";
                s += &datum(&long);
            }
        }
        s
    }

    fn fields(d: &Doc) -> Vec<String> {
        let mut v: Vec<String> = d.notes.iter().map(|n| n.1.clone()).collect();
        v.sort();
        v
    }

    #[test]
    fn three_reaction_rdf_round_trips_with_its_fields() {
        let text = three_reactions();
        let d = Doc::parse(&text, "rdf").unwrap();
        assert_eq!(d.arrows.len(), 3);
        assert_eq!(d.notes.len(), 10);
        assert!(d.notes.iter().any(|n| n.1 == "RXN:YIELD: 92"));
        assert!(d.notes.iter().any(|n| n.1 == "RIREG: 101"));
        assert!(d.notes.iter().any(|n| n.1 == format!("NOTE: {}", "x".repeat(150))));
        let eq: Vec<String> = (0..3).map(|i| d.sides(i)).collect();
        assert_eq!(eq[2], "C2H4O2 + CH4O > C3H6O2", "{eq:?}");
        let again = write(&d).unwrap();
        assert!(again.starts_with("$RDFILE 1\n$DATM "));
        assert_eq!(again.matches("$RFMT $RIREG").count(), 3);
        assert!(again.lines().all(|l| l.chars().count() <= LINE));
        let back = Doc::parse(&again, "rdf").unwrap();
        assert_eq!(back.arrows.len(), 3);
        assert_eq!(fields(&back), fields(&d));
        for (i, e) in eq.iter().enumerate() {
            assert_eq!(&back.sides(i), e);
        }
        // Each record keeps its own fields (the yields stay in order).
        let yields: Vec<&str> = again.lines().filter(|l| l.starts_with("$DATUM ") && l.len() < 12).collect();
        assert_eq!(yields, ["$DATUM 85", "$DATUM 92", "$DATUM 71"]);
    }

    #[test]
    fn molecule_records_and_structure_data() {
        let mol = Doc::from_smiles("c1ccccc1").unwrap().to_mol().unwrap();
        let text = format!(
            "$RDFILE 1\n$MFMT $MIREG 7\n{mol}$DTYPE NAME\n$DATUM benzene\n$DTYPE SOLVENT\n$DATUM $MFMT\n{}$MFMT\n{}",
            Doc::from_smiles("O").unwrap().to_mol().unwrap(),
            Doc::from_smiles("CCN").unwrap().to_mol().unwrap()
        );
        let d = Doc::parse(&text, "rdf").unwrap();
        assert_eq!(d.groups().len(), 2);
        assert!(d.notes.iter().any(|n| n.1 == "NAME: benzene"));
        assert!(d.notes.iter().any(|n| n.1 == "SOLVENT: O"));
        let out = write(&d).unwrap();
        assert!(out.contains("$MFMT $MIREG 7\n"));
        assert_eq!(out.matches("$MFMT").count(), 2);
        // Benzene's record comes first and keeps its fields.
        let first = out.split("$MFMT").nth(1).unwrap();
        assert!(first.contains("$DTYPE NAME\n$DATUM benzene") && first.contains("SOLVENT"));
        // Free text under a structure is written as a comment field.
        let mut e = Doc::from_smiles("CC").unwrap();
        e.notes.push(Caption::plain(vec2(0., 60.), "made by hand".into()));
        assert!(write(&e).unwrap().contains("$DTYPE COMMENT\n$DATUM made by hand\n"));
        assert!(write(&Doc::default()).is_err());
        assert!(Doc::parse("$RDFILE 1\n$DTYPE X\n$DATUM y\n", "rdf").is_err());
        assert!(Doc::parse("hello", "rdf").is_err());
    }

    #[test]
    fn rgfile_wraps_plain_structures_and_reads_back() {
        let d = Doc::from_smiles("c1ccccc1CC").unwrap();
        let rg = rgfile(&d).unwrap();
        assert!(rg.starts_with("$MDL") && rg.trim_end().ends_with("$END MOL"));
        let back = Doc::parse(&rg, "rgf").unwrap();
        assert_eq!(back.summary(), d.summary());
        assert!(timestamp().len() == 14);
    }
}
