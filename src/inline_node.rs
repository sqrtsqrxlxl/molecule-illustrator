//! R19-1: inline residues carry their structure (X6f).
//!
//! ChemDraw 23 writes a HELM monomer it has no definition for as a
//! `Monomer` node with no structure inside (fixture 41h), and flags that
//! node `Warning="ChemDraw can't interpret this label."`; ChemScript, its
//! chemistry library, leaves such a node's atoms out of the formula. A
//! document monomer (a node with an inner `<fragment>`, `user_monomer_chain`'s
//! `Lys1`) reads with its atoms. So Bondpaper writes each inline residue's
//! node ([`node`]) with an inner fragment holding the residue's atoms, its
//! `[*:n]` points as numbered `ExternalConnectionPoint`s laid out as a
//! library node's (`monomer_write::node_structure`), `ConnectionOrder` /
//! `BondOrdering`, and `monomerFormula` / `monomerAttachments` /
//! `monomerAttachmentStructure_Rn` filled as for library monomers. Its
//! `monomerSymbol` stays the inline SMILES, so the chain copies as the same
//! HELM; `Warning` is never written.
//!
//! [`DOCUMENT_MONOMER`] switches to the fallback form: the residue as a
//! document monomer with a generated symbol (`X` and the node id) and the
//! SMILES in a private tag ([`SMILES_TAG`]) for Bondpaper's own reading.
//! ChemScript reads both forms with the residue's atoms (2026-12-19,
//! `tools/cs_check.py`), so the inline-SMILES form is the default.
//!
//! Reading ([`read_symbol`]): an inline node with a fragment is read from
//! the fragment when its structure and the SMILES disagree; a node with no
//! fragment (ChemDraw's 41h) is read from its SMILES, as before.
use crate::model::Doc;
use crate::monomers::{Monomer, PolymerType, Role};
use emath::Vec2 as V;
use roxmltree::Node;

/// Write inline residues as document monomers (`X…` symbols) instead of
/// inline-SMILES nodes with a structure. Off: ChemScript reads both forms
/// alike, and the inline form keeps ChemDraw's Copy As HELM SMILES.
pub const DOCUMENT_MONOMER: bool = false;

/// The private object tag that holds the inline SMILES of a node written
/// in the document-monomer form.
pub const SMILES_TAG: &str = "BondpaperInlineSmiles";

#[cfg(test)]
thread_local! {
    static FORM: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
}

/// Whether nodes are written in the document-monomer form.
pub fn document_form() -> bool {
    #[cfg(test)]
    if let Some(v) = FORM.with(|f| f.get()) {
        return v;
    }
    DOCUMENT_MONOMER
}

/// Runs `f` with the document-monomer form on (`true`) or off.
#[cfg(test)]
pub fn with_document_form<T>(on: bool, f: impl FnOnce() -> T) -> T {
    let was = FORM.with(|x| x.replace(Some(on)));
    let out = f();
    FORM.with(|x| x.set(was));
    out
}

/// The monomer of inline SMILES `smiles` with ChemDraw's caps (OH on a
/// carbonyl carbon, else H; `monomerAttachments` `R1 H,R2 OH,`), symbol
/// `symbol` and name `name`.
pub fn node_monomer(smiles: &str, symbol: &str, name: &str, natural: &str) -> Option<Monomer> {
    let plain = crate::inline_chain::inline_monomer(smiles)?;
    let b = plain.build().ok()?;
    let x = &b.doc;
    let mut caps: Vec<(u8, &str)> = vec![];
    for &(r, _, a) in &b.attach {
        let carbonyl = x.atoms[a].e == "C" && x.bonds.iter().any(|y| (y.0 == a || y.1 == a) && y.2 == 2 && x.atoms[y.0 + y.1 - a].e == "O");
        caps.push((r, if carbonyl { "OH" } else { "H" }));
    }
    let m = Monomer::new(symbol, name, PolymerType::Peptide, Role::Backbone, natural, smiles, &caps);
    m.build().ok()?;
    Some(m)
}

/// The inline residue's monomer node: in R order, `ports` are (R, bond id)
/// and become `BondOrdering` and the fragment's `ConnectionOrder`. `symbol`
/// is the generated document-monomer symbol in the fallback form (`None`:
/// the inline-SMILES form). `None` when the residue's structure cannot be
/// written (the caller then writes the chain in the text-label form).
#[allow(clippy::too_many_arguments)]
pub fn node(smiles: &str, symbol: Option<&str>, id: usize, ports: &[(u8, usize)], residue: Option<usize>, annotated: bool, p: V, pos: &dyn Fn(V) -> String, next: &mut usize) -> Option<String> {
    let (sym, name, natural) = match symbol {
        Some(s) => (s.to_string(), s.to_string(), "X"),
        None => (smiles.to_string(), String::new(), ""),
    };
    let m = node_monomer(smiles, &sym, &name, natural)?;
    let (frag, inner, point_ids) = crate::monomer_write::node_structure(&m, p, pos, next)?;
    let number = residue.map(|n| format!(r#" ResidueID="{n}""#)).unwrap_or_default();
    let (mut co, mut bo) = (String::new(), String::new());
    if !ports.is_empty() {
        let order: Vec<String> = ports.iter().map(|(r, _)| point_ids.get(r).map_or("0".into(), |x| x.to_string())).collect();
        co = format!(r#" ConnectionOrder="{}""#, order.join(" "));
        bo = format!(r#" BondOrdering="{}""#, ports.iter().map(|x| x.1.to_string()).collect::<Vec<_>>().join(" "));
    }
    let mut s = format!(r#"<n id="{id}" p="{}" NodeType="Monomer" ExternalConnectionType="Peptide"{number}{bo}>"#, pos(p));
    s += &format!(r#"<fragment id="{frag}"{co}>{inner}</fragment>"#);
    s += &format!(
        r#"<t p="{}" LabelJustification="Center" Justification="Center" LabelAlignment="Center"><s font="3" size="10">{}</s></t>"#,
        pos(p),
        crate::files::escape(&sym)
    );
    let mut strings: Vec<(String, String)> = vec![
        ("monomerSymbol".into(), sym.clone()),
        ("monomerName".into(), name),
        ("monomerNaturalAnalog".into(), natural.to_string()),
        ("monomerAttachments".into(), crate::monomer_write::attachments_text(&m.caps)),
        ("monomerFormula".into(), crate::monomer_write::monomer_formula(&m).unwrap_or_default()),
        ("monomerCreatedDate".into(), String::new()),
    ];
    if symbol.is_some() {
        strings.push((SMILES_TAG.into(), smiles.to_string()));
    }
    for (r, cap) in &m.caps {
        strings.push((format!("monomerAttachmentStructure_R{r}"), crate::monomer_write::cap_structure(*r, cap)));
    }
    s += &crate::monomer_write::tags(
        &[("monomerPolymerType", crate::monomer_form::polymer_code(PolymerType::Peptide)), ("monomerType", crate::monomer_form::role_code(Role::Backbone)), ("monomerInline", 0)],
        &strings,
        next,
    );
    if let Some(n) = residue.filter(|_| !annotated) {
        s += &format!(r#"<annotation Keyword="Residue" Content="{n}"/>"#);
    }
    Some(s + "</n>")
}

/// A generated document-monomer symbol for the inline residue written as
/// node `id`: `X<id>`, made unique against the library and `d`'s monomers.
pub fn generated_symbol(d: &Doc, id: usize) -> String {
    let lib = crate::monomers::global();
    let mut s = format!("X{id}");
    while lib.find(PolymerType::Peptide, &s).is_some() || d.monomers.iter().any(|m| m.symbol == s) {
        s.push('x');
    }
    s
}

fn tag<'a>(n: Node<'a, 'a>, name: &str) -> Option<&'a str> {
    crate::monomer_form::tag(n, name).map(str::trim).filter(|s| !s.is_empty())
}

/// The inline SMILES a node declares: the private tag of the
/// document-monomer form, else a `monomerSymbol` (or label) with `[*:n]`
/// points. `None` for any other node.
pub fn declared(n: Node) -> Option<String> {
    if let Some(s) = tag(n, SMILES_TAG).filter(|s| s.contains("[*:") && s.len() <= 2000) {
        return Some(s.to_string());
    }
    let symbol = tag(n, "monomerSymbol").map(str::to_string).unwrap_or_else(|| crate::monomer_form::label_text(n).trim().to_string());
    (symbol.contains("[*:") && crate::monomers::global().find(PolymerType::Peptide, &symbol).is_none()).then_some(symbol)
}

/// The inline SMILES of an inner fragment: its atoms, each
/// `ExternalConnectionPoint` as `[*:n]` (n its `ExternalConnectionNum`),
/// in Bondpaper's canonical spelling.
pub fn fragment_smiles(f: Node) -> Option<String> {
    let text = &f.document().input_text()[f.range()];
    if text.len() > 200_000 {
        return None;
    }
    let mut d = Doc::parse(&format!("<CDXML><page>{text}</page></CDXML>"), "cdxml").ok()?;
    let rs: Vec<u8> = f
        .children()
        .filter(|c| c.has_tag_name("n") && c.attribute("NodeType") == Some("ExternalConnectionPoint"))
        .map(|c| c.attribute("ExternalConnectionNum").and_then(|v| v.trim().parse::<u8>().ok()).unwrap_or(0))
        .collect();
    let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
    if stars.is_empty() || stars.len() != rs.len() || d.atoms.len() > 400 || rs.iter().any(|&r| r == 0 || r > 32) {
        return None;
    }
    let mut seen = vec![];
    for (&i, &r) in stars.iter().zip(&rs) {
        if seen.contains(&r) || d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() != 1 {
            return None;
        }
        seen.push(r);
        d.atoms[i].map = r as u16;
    }
    canonical_of(d)
}

fn canonical_of(mut d: Doc) -> Option<String> {
    for a in &mut d.atoms {
        a.fixed_h = None
    }
    crate::monomer_manager::stereo_smiles(&crate::helm_read::in_canonical_order(&d)).ok().filter(|s| !s.is_empty())
}

/// SMILES `s` in the spelling [`fragment_smiles`] gives.
fn canonical(s: &str) -> Option<String> {
    canonical_of(Doc::from_smiles(s).ok()?)
}

/// The inline SMILES node `n` stands for, or `None` when it is no inline
/// node: what it declares ([`declared`]), unless its inner fragment holds
/// another structure, which wins (R19-1).
pub fn read_symbol(n: Node) -> Option<String> {
    let said = declared(n)?;
    let Some(f) = n.children().find(|c| c.has_tag_name("fragment")) else { return Some(said) };
    match fragment_smiles(f) {
        Some(theirs) if canonical(&said).as_deref() != Some(theirs.as_str()) => Some(theirs),
        _ => Some(said),
    }
}
