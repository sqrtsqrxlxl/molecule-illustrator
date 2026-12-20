//! Exchange of atom labels (contract C2): CDXML nickname/fragment nodes with
//! an inner fragment, and MDL superatom (SUP) S-groups.
use crate::{
    files::{atom_attributes, bond_attributes, escape, Result},
    labels::{is_label, storable},
    model::*,
};
use emath::Vec2 as V;

/// Expanded view of a drawing used to write label nodes.
pub struct Labels<'a> {
    doc: &'a Doc,
    /// The expansion with the residues' configuration, made once when a
    /// label node needs it (R23-0: a strand written in the monomer form
    /// never does, and its layout costs most of a 100-mer's CDXML).
    exp: std::cell::OnceCell<Option<(Doc, Vec<usize>)>>,
    /// Biopolymer chains, made once when a residue node needs them.
    chains: std::cell::OnceCell<Vec<crate::biopoly::Chain>>,
    /// For each written residue node, the drawing's bond at each of its
    /// connection points, for its `BondOrdering` (R14-2).
    orders: std::cell::RefCell<std::collections::HashMap<usize, Vec<Option<usize>>>>,
    /// The monomers the document carries, made once when a residue node
    /// needs them (R15-2: written in ChemDraw's monomer form).
    carried: std::cell::OnceCell<Vec<crate::monomer_libs::Entry>>,
    /// Residues written as their label text alone: their expansion would
    /// hold an over-full atom (R20-1, `residue_export::overfull_residues`),
    /// made once when needed.
    overfull: std::cell::OnceCell<Vec<usize>>,
}

impl<'a> Labels<'a> {
    pub fn new(doc: &'a Doc) -> Self {
        Self {
            doc,
            exp: Default::default(),
            chains: Default::default(),
            orders: Default::default(),
            carried: Default::default(),
            overfull: Default::default(),
        }
    }
    /// The expanded drawing and the drawing atom of each of its atoms.
    fn exp(&self) -> Option<&(Doc, Vec<usize>)> {
        // With the residues' configuration (R19-P), same atom order.
        self.exp.get_or_init(|| crate::residue_export::configured(self.doc)).as_ref()
    }
    fn overfull(&self) -> &[usize] {
        self.overfull.get_or_init(|| crate::residue_export::overfull_residues(self.doc))
    }
    /// ` BondOrdering="…"` for residue node `j` once its outer bonds have
    /// ids (`id_of` gives the id of the bond between two atoms), or nothing
    /// (R14-2: the reference program's form for which attachment point
    /// each bond uses, `crate::bio_forms`).
    pub fn bond_ordering(&self, j: usize, id_of: &dyn Fn(usize, usize) -> Option<usize>, second_of: &dyn Fn(usize) -> Option<usize>) -> String {
        match self.orders.borrow().get(&j) {
            Some(v) => crate::bio_forms::bond_ordering(v, self.doc, id_of, second_of),
            None => String::new(),
        }
    }
    /// Atoms of the expansion of label atom `j` (the attachment atom first).
    pub fn members(&self, j: usize) -> Option<Vec<usize>> {
        let (e, origin) = self.exp()?;
        if !is_label(self.doc, j) || e.atoms[j].e == "R" && self.doc.atoms[j].e != "R" || self.overfull().contains(&j) {
            return None;
        }
        let n = self.doc.atoms.len();
        Some(
            std::iter::once(j)
                .chain((n..e.atoms.len()).filter(|&x| origin[x] == j))
                .collect(),
        )
    }
    /// CDXML node for atom `j` when it carries a label, else `None`.
    /// `written` is the label's kept ChemDraw text (R8-T), written in
    /// place of the generated one.
    pub fn node(&self, j: usize, pos: &dyn Fn(V) -> String, next: &mut usize, written: Option<&str>) -> Option<String> {
        // A BLOB named like an element (`Au`, `Si`, `C`) is still a BLOB
        // node, not that element (review of round 16).
        if !is_label(self.doc, j) && !crate::blob::is_blob(self.doc, j) {
            return None;
        }
        let a = &self.doc.atoms[j];
        // Alignment and rotation of the label (R7-1).
        let text = match written {
            Some(t) => t.to_string(),
            None => format!(
                r#"<t p="{}"{}><s font="3" size="10" face="96">{}</s></t>"#,
                pos(a.p),
                crate::cdxml_attrs::label_t_attrs(a),
                // A residue in the one-letter style shows its code (R13-3).
                escape(&crate::residue_lib::shown(self.doc, j).unwrap_or_else(|| a.e.clone()))
            ),
        };
        let charge = if a.q != 0 {
            format!(r#" Charge="{}""#, a.q)
        } else {
            String::new()
        };
        // A BLOB, and a residue of a carried monomer, in ChemDraw 23's
        // monomer form (R15-2, `crate::monomer_form`).
        if let Some(xml) = crate::monomer_form::blob_node(self.doc, j, &text, pos, next) {
            return Some(xml);
        }
        if crate::biopoly::is_residue(self.doc, j) {
            let carried = self.carried.get_or_init(|| crate::monomer_libs::carried(self.doc));
            if let Some((e, m)) = crate::monomer_form::carried_residue(self.doc, j, carried) {
                let chains = self.chains.get_or_init(|| crate::biopoly::chains(self.doc));
                if let Some((xml, bonds)) = crate::monomer_form::residue_node(self.doc, j, &e, &m, &text, pos, next, chains) {
                    self.orders.borrow_mut().insert(j, bonds);
                    return Some(xml);
                }
            }
        }
        let Some(members) = self.members(j) else {
            // A hydrogen count set on a generic label (R12-W: ChemDraw's
            // templates set it on X).
            let h = a.fixed_h.map(|h| format!(r#" NumHydrogens="{h}""#)).unwrap_or_default();
            return Some(format!(
                r#"<n id="{}" p="{}" NodeType="GenericNickname" GenericNickname="{}"{charge}{h}>{text}</n>"#,
                j + 2,
                pos(a.p),
                escape(&a.e)
            ));
        };
        let (e, _) = self.exp()?;
        let kind = if crate::nicknames::nickname(&a.e).is_some() {
            "Nickname"
        } else {
            "Fragment"
        };
        let mut s = format!(
            r#"<n id="{}" p="{}" NodeType="{kind}"{charge}><fragment id="{}">"#,
            j + 2,
            pos(a.p),
            *next
        );
        *next += 1;
        let mut ids = std::collections::HashMap::new();
        // Aligned inner labels kept from a ChemDraw residue (R8-4).
        let mut inner = crate::residue_labels::Writer::new(self.doc, j);
        for &x in &members {
            ids.insert(x, *next);
            let t = inner.next(&e.atoms[x].e, &pos(e.atoms[x].p));
            s += &format!(
                r#"<n id="{}" p="{}" {}{}"#,
                *next,
                pos(e.atoms[x].p),
                atom_attributes(&e.atoms[x]),
                if t.is_empty() { "/>".to_string() } else { format!(">{t}</n>") }
            );
            *next += 1
        }
        // One external connection point per outer bond, in bond order (a
        // residue's in R order, with its `BondOrdering`, R14-2).
        let (_, origin) = self.exp()?;
        let chains = || self.chains.get_or_init(|| crate::biopoly::chains(self.doc)).clone();
        let ports = crate::bio_forms::ports(self.doc, e, origin, j, &members, &chains);
        if self.doc.source.is_none() && crate::biopoly::is_residue(self.doc, j) {
            self.orders.borrow_mut().insert(j, ports.iter().map(|p| p.bond).collect());
        }
        for p in &ports {
            let (Some(&inside), outside) = (ids.get(&p.inside), p.outside) else { continue };
            let port = *next;
            s += &format!(
                r#"<n id="{port}" p="{}" NodeType="ExternalConnectionPoint"/><b id="{}" B="{inside}" E="{port}"/>"#,
                pos(e.atoms[outside].p),
                port + 1
            );
            *next += 2
        }
        for (bi, b) in e.bonds.iter().enumerate() {
            if let (Some(&x), Some(&y)) = (ids.get(&b.0), ids.get(&b.1)) {
                s += &format!(
                    r#"<b id="{}" B="{x}" E="{y}" {}/>"#,
                    *next,
                    bond_attributes(e, bi, b.2)
                );
                *next += 1
            }
        }
        Some(s + "</fragment>" + &text + "</n>")
    }
}

/// Label text of a CDXML nickname, fragment or generic node that Bondpaper
/// keeps as one labeled atom. Nodes whose text is not a known nickname or
/// formula return `None` and are imported through their inner fragment.
pub fn node_label(n: roxmltree::Node) -> Option<String> {
    let text = || {
        let t = n.children().find(|c| c.has_tag_name("t"))?;
        let s: String = t
            .descendants()
            .filter(|x| x.is_text())
            .filter_map(|x| x.text())
            .collect();
        let s = s.trim().to_string();
        (!s.is_empty() && storable(&s)).then_some(s)
    };
    match n.attribute("NodeType")? {
        "GenericNickname" => {
            let g = n.attribute("GenericNickname")?;
            (g != "R" && storable(g)).then(|| g.to_string())
        }
        "Unspecified" => text().map(latin_nickname),
        "Nickname" | "Fragment" | "Monomer" => {
            let s = latin_nickname(text()?);
            // A peptide residue shown in the one-letter style ("A", "c"
            // for D-Cys) is that residue, not the element (R13-3).
            if n.attribute("ExternalConnectionType") == Some("Peptide") {
                let mut cs = s.chars();
                if let (Some(c), None) = (cs.next(), cs.next()) {
                    if let Some(l) = crate::residue_lib::from_one_letter(c) {
                        return Some(l);
                    }
                }
            }
            crate::labels::parse(&s).expansion.is_some().then_some(s)
        }
        _ => None,
    }
}

/// A nickname whose Symbol-font letters a written label shows as Greek
/// ("βAla", R8-T `crate::labeltext`) is the nickname ChemDraw names with the
/// Latin letter ("bAla"), so that a CDXML round trip keeps the label.
fn latin_nickname(s: String) -> String {
    if s.is_ascii() || crate::nicknames::nickname(&s).is_some() {
        return s;
    }
    let latin: String = s
        .chars()
        .map(|c| if c.is_ascii() { c } else { (' '..='~').find(|&l| crate::chemtext::from_symbol(l) == c).unwrap_or(c) })
        .collect();
    if latin != s && crate::nicknames::nickname(&latin).is_some() {
        latin
    } else {
        s
    }
}

/// V2000 superatom S-group lines for the labels of `doc`, numbered in the
/// atom order of `labels::expand_all` (which `to_mol` writes).
pub fn mol_sgroups(doc: &Doc) -> String {
    let labels = Labels::new(doc);
    let Some((e, origin)) = labels.exp() else {
        return String::new();
    };
    let owner = |x: usize| if x < doc.atoms.len() { x } else { origin[x] };
    let mut out = String::new();
    let mut n = 0;
    for j in 0..doc.atoms.len() {
        let Some(members) = labels.members(j) else {
            continue;
        };
        let crossing: Vec<usize> = e
            .bonds
            .iter()
            .enumerate()
            .filter(|(_, b)| members.contains(&b.0) != members.contains(&b.1))
            .map(|(k, _)| k + 1)
            .collect();
        // Two bonds to the same other label (a two-residue ring, a lactam
        // between neighbours): ChemDraw's molfile reader keeps one bond
        // between two superatoms and fills the other ends with hydrogens
        // (verify-19, ChemScript: cyclic dinucleotides read with two more
        // H). Such labels are written as their atoms only.
        let mut others: Vec<usize> = crossing
            .iter()
            .map(|&k| {
                let b = &e.bonds[k - 1];
                owner(if members.contains(&b.0) { b.1 } else { b.0 })
            })
            .filter(|&o| o != j && labels.members(o).is_some())
            .collect();
        others.sort_unstable();
        if others.windows(2).any(|w| w[0] == w[1]) {
            continue;
        }
        n += 1;
        out += &format!("M  STY  1 {n:3} SUP\n");
        for chunk in members.chunks(15) {
            out += &format!("M  SAL {n:3}{:3}", chunk.len());
            for &a in chunk {
                out += &format!(" {:3}", a + 1)
            }
            out.push('\n')
        }
        for chunk in crossing.chunks(15) {
            out += &format!("M  SBL {n:3}{:3}", chunk.len());
            for &b in chunk {
                out += &format!(" {b:3}")
            }
            out.push('\n')
        }
        out += &format!("M  SMT {n:3} {}\n", doc.atoms[j].e);
    }
    out
}

/// Superatom S-groups read from a molfile.
#[derive(Default, Debug)]
pub struct Sgroups {
    sup: Vec<usize>,
    expanded: Vec<usize>,
    atoms: std::collections::HashMap<usize, Vec<usize>>,
    label: std::collections::HashMap<usize, String>,
}

impl Sgroups {
    /// Reads one `M  S…` property line; false when the line is not an S-group line.
    pub fn read(&mut self, l: &str) -> Result<bool> {
        let key = l.get(3..6).unwrap_or("");
        if !l.starts_with("M  S")
            || !matches!(
                key,
                "STY"
                    | "SLB"
                    | "SAL"
                    | "SBL"
                    | "SMT"
                    | "SDS"
                    | "SCN"
                    | "SST"
                    | "SPL"
                    | "SNC"
                    | "SBV"
                    | "SDI"
                    | "SAP"
                    | "SCL"
                    | "SDT"
                    | "SDD"
                    | "SCD"
                    | "SED"
                    | "SPA"
                    | "SBT"
            )
        {
            return Ok(false);
        }
        let num = |s: &str| {
            s.trim()
                .parse::<usize>()
                .map_err(|_| format!("Bad {key} line"))
        };
        let rest = l.get(6..).unwrap_or("");
        match key {
            "STY" => {
                let f: Vec<&str> = rest.split_whitespace().collect();
                for pair in f.get(1..).unwrap_or(&[]).chunks(2) {
                    if let [i, t] = pair {
                        if *t == "SUP" {
                            self.sup.push(num(i)?)
                        }
                    }
                }
            }
            "SAL" => {
                let f: Vec<&str> = rest.split_whitespace().collect();
                let i = num(f.first().ok_or("Bad SAL line")?)?;
                let list = self.atoms.entry(i).or_default();
                for a in f.iter().skip(2) {
                    list.push(num(a)?.checked_sub(1).ok_or("Bad SAL atom")?)
                }
            }
            "SMT" => {
                let i = num(rest.get(..4).unwrap_or(rest))?;
                self.label
                    .insert(i, rest.get(4..).unwrap_or("").trim().to_string());
            }
            "SDS" => {
                let f: Vec<&str> = rest.split_whitespace().collect();
                if f.first() == Some(&"EXP") {
                    for i in f.iter().skip(2) {
                        self.expanded.push(num(i)?)
                    }
                }
            }
            _ => {}
        }
        Ok(true)
    }
    /// Contracts every collapsed superatom group with one external bond into
    /// a labeled atom. Groups that cannot be contracted stay expanded.
    pub fn apply(&self, d: &mut Doc) {
        let mut index: Vec<Option<usize>> = (0..d.atoms.len()).map(Some).collect();
        for g in &self.sup {
            if self.expanded.contains(g) {
                continue;
            }
            let (Some(atoms), Some(label)) = (self.atoms.get(g), self.label.get(g)) else {
                continue;
            };
            let ids: Option<Vec<usize>> = atoms
                .iter()
                .map(|&a| index.get(a).copied().flatten())
                .collect();
            let Some(ids) = ids else { continue };
            if label.is_empty() || !storable(label) {
                continue;
            }
            // `contract` keeps the member that carries the external bond.
            let kept =
                d.bonds
                    .iter()
                    .find_map(|b| match (ids.contains(&b.0), ids.contains(&b.1)) {
                        (true, false) => Some(b.0),
                        (false, true) => Some(b.1),
                        _ => None,
                    });
            let Some(kept) = kept else { continue };
            if d.contract(&ids, label).is_err() {
                continue;
            }
            let gone: Vec<usize> = ids.iter().copied().filter(|&x| x != kept).collect();
            for slot in index.iter_mut() {
                if let Some(c) = *slot {
                    *slot = if gone.contains(&c) {
                        None
                    } else {
                        Some(c - gone.iter().filter(|&&r| r < c).count())
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::model::*;

    fn labeled(label: &str) -> Doc {
        let mut d = Doc::from_smiles("CC(=O)C").unwrap();
        d.set_label(3, label);
        d
    }

    #[test]
    fn ome_survives_mol_with_same_formula() {
        let d = labeled("OMe");
        let mol = d.to_mol().unwrap();
        assert!(
            mol.contains("M  STY  1   1 SUP") && mol.contains("M  SMT   1 OMe"),
            "{mol}"
        );
        let back = Doc::parse(&mol, "mol").unwrap();
        assert_eq!(back.summary().0, d.summary().0);
        assert_eq!(back.atoms.len(), d.atoms.len());
        assert!(back.atoms.iter().any(|a| a.e == "OMe"));
        // An expanded-display S-group stays as atoms but keeps the formula.
        let exp = mol.replace("M  SMT   1 OMe\n", "M  SMT   1 OMe\nM  SDS EXP  1   1\n");
        let back = Doc::parse(&exp, "mol").unwrap();
        assert!(back.atoms.iter().all(|a| a.e != "OMe"));
        assert_eq!(back.summary().0, d.summary().0);
        // SMILES and V3000 carry the expansion too.
        assert_eq!(
            Doc::from_smiles(&d.smiles().unwrap()).unwrap().summary().0,
            d.summary().0
        );
    }

    #[test]
    fn labels_survive_cdxml_as_nickname_nodes() {
        for label in ["OMe", "CO2Me", "Ph", "CH2OH", "R1"] {
            let d = labeled(label);
            let xml = d.cdxml();
            assert!(xml.contains(&format!(">{label}</s></t>")), "{label}: {xml}");
            if label != "R1" {
                assert!(xml.contains("ExternalConnectionPoint"), "{label}");
            }
            let back = Doc::parse(&xml, "cdxml").unwrap();
            assert_eq!(back.atoms.len(), d.atoms.len(), "{label}");
            assert_eq!(back.atoms[3].e, label);
            assert_eq!(back.summary(), d.summary(), "{label}");
        }
        assert!(labeled("Ph").cdxml().contains("NodeType=\"Nickname\""));
        assert!(labeled("CH2OH").cdxml().contains("NodeType=\"Fragment\""));
    }

    #[test]
    fn chemdraw_nickname_node_imports_as_label() {
        let xml = r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="30 0" NodeType="Nickname"><fragment id="9"><n id="3" p="30 0"/><n id="4" p="45 -26"/><n id="5" p="75 -26"/><n id="6" p="90 0"/><n id="7" p="75 26"/><n id="8" p="45 26"/><n id="10" NodeType="ExternalConnectionPoint" p="0 0"/><b B="10" E="3"/><b B="3" E="4" Order="2"/><b B="4" E="5"/><b B="5" E="6" Order="2"/><b B="6" E="7"/><b B="7" E="8" Order="2"/><b B="8" E="3"/></fragment><t p="30 0"><s>Ph</s></t></n><b B="1" E="2"/></fragment></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        assert_eq!(d.atoms.len(), 2);
        assert_eq!(d.atoms[1].e, "Ph");
        assert_eq!(d.summary().0, "C7H8");
    }
}
