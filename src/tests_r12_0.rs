//! R12-0: small leftovers of the round-12 wave-1 packages.
//!
//! - CDXML values the CDX writer cannot keep in their exact spelling (a
//!   line height "3.90" or off the 1/20 pt grid, base64 broken into lines,
//!   an older ChemDraw's `AminoAcidTermini="H/OH"`) now reach ChemDraw as
//!   native CDX properties; Bondpaper still reads back the exact text.
//! - A recoloured gel keeps ChemDraw's plate bounds (colour changes no
//!   bounds); any other edit still drops them.
//! - Copy As HELM recognises a disulfide between neighbouring cysteines.
use crate::model::Doc;
use emath::vec2;

/// The CDX as a reader that skips Bondpaper's private properties sees it
/// (ChemDraw ignores property tags it does not know, 0x7bd0/0x7bd1).
fn without_private(cdx: &[u8]) -> Vec<u8> {
    let mut out = cdx[..28].to_vec();
    let mut i = 28;
    while i + 2 <= cdx.len() {
        let t = u16::from_le_bytes([cdx[i], cdx[i + 1]]);
        if t == 0 {
            out.extend(&cdx[i..i + 2]);
            i += 2;
        } else if t & 0x8000 != 0 {
            out.extend(&cdx[i..i + 6]);
            i += 6;
        } else {
            let (mut n, mut head) = (usize::from(u16::from_le_bytes([cdx[i + 2], cdx[i + 3]])), 4);
            if n == 0xffff {
                n = u32::from_le_bytes(cdx[i + 4..i + 8].try_into().unwrap()) as usize;
                head = 8;
            }
            if t != 0x7bd0 && t != 0x7bd1 {
                out.extend(&cdx[i..i + head + n]);
            }
            i += head + n;
        }
    }
    out
}

/// Attribute `k` of the element with id `id`.
fn attr_of(xml: &str, id: &str, k: &str) -> Option<String> {
    let d = roxmltree::Document::parse(xml).unwrap();
    let v = d.descendants().find(|n| n.attribute("id") == Some(id))?.attribute(k).map(str::to_string);
    v
}

/// Hand-written: two captions, a sequence fragment and a picture whose
/// values are spelled as older ChemDraw CDXML spells them.
const ODD: &str = r#"<?xml version="1.0" encoding="UTF-8"?><CDXML><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1"><t id="12" p="10 10" LineHeight="3.90"><s font="3" size="10" face="0">a</s></t><t id="13" p="10 30" LineHeight="3.33"><s font="3" size="10" face="0">b</s></t><t id="14" p="10 50" LineHeight="12.5"><s font="3" size="10" face="0">c</s></t><fragment id="15" AminoAcidTermini="H/OH"/><embeddedobject id="16" BoundingBox="0 0 10 10" CompressedEnhancedMetafile="AAEC AwQF"/></page></CDXML>"#;

#[test]
fn values_in_another_spelling_reach_chemdraw_as_native_cdx() {
    let cdx = crate::cdx::from_cdxml(ODD).unwrap();
    // Bondpaper reads back exactly what it wrote.
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    for (id, k, v) in [
        ("12", "LineHeight", "3.90"),
        ("13", "LineHeight", "3.33"),
        ("14", "LineHeight", "12.5"),
        ("15", "AminoAcidTermini", "H/OH"),
        ("16", "CompressedEnhancedMetafile", "AAEC AwQF"),
    ] {
        assert_eq!(attr_of(&back, id, k).as_deref(), Some(v), "{k} of {id}: {back}");
    }
    // ChemDraw, which skips the private copies, gets the native values.
    let seen = crate::cdx::to_cdxml(&without_private(&cdx)).unwrap();
    for (id, k, v) in [
        ("12", "LineHeight", "3.9"),
        ("13", "LineHeight", "3.35"),
        ("14", "LineHeight", "12.5"),
        ("15", "AminoAcidTermini", "HOH"),
        ("16", "CompressedEnhancedMetafile", "AAECAwQF"),
    ] {
        assert_eq!(attr_of(&seen, id, k).as_deref(), Some(v), "{k} of {id}: {seen}");
    }
    // A value already in ChemDraw's spelling has no private copy.
    let private = |name: &[u8]| cdx.windows(name.len() + 1).filter(|w| w[..name.len()] == *name && w[name.len()] == 0).count();
    assert_eq!(private(b"LineHeight"), 2);
    assert_eq!(private(b"AminoAcidTermini"), 1);
    assert_eq!(private(b"CompressedEnhancedMetafile"), 1);
    // Values with no sensible native form stay private only.
    let bad = ODD.replace("3.90", "1e9").replace("H/OH", "X/Y");
    let cdx = crate::cdx::from_cdxml(&bad).unwrap();
    let seen = crate::cdx::to_cdxml(&without_private(&cdx)).unwrap();
    assert_eq!(attr_of(&seen, "12", "LineHeight"), None);
    assert_eq!(attr_of(&seen, "15", "AminoAcidTermini"), None);
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    assert_eq!(attr_of(&back, "12", "LineHeight").as_deref(), Some("1e9"));
    assert_eq!(attr_of(&back, "15", "AminoAcidTermini").as_deref(), Some("X/Y"));
}

#[test]
fn a_recoloured_chemdraw_gel_keeps_its_plate_bounds() {
    let bounds = |d: &Doc| {
        let xml = d.cdxml();
        let x = roxmltree::Document::parse(&xml).unwrap();
        let v = x.descendants().find(|n| n.has_tag_name("gepplate")).and_then(|n| n.attribute("BoundingBox")).map(str::to_string);
        v
    };
    let original = Doc::parse(crate::tests_r12_3::GEL, "cdxml").unwrap();
    assert_eq!(bounds(&original).as_deref(), Some("71.25 91.5 300 412.75"));
    // Band colour, a band's own colour and transparency: still ChemDraw's.
    let mut d = original.clone();
    d.gels[0].band_color = [200, 0, 0];
    d.gels[0].lanes[0].bands[0].color = Some([0, 0, 255]);
    d.gels[0].transparent = !d.gels[0].transparent;
    assert_eq!(bounds(&d), bounds(&original));
    // Also after a .bond save and through CDX.
    let again: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
    assert_eq!(bounds(&again), bounds(&original));
    let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(bounds(&cdx), bounds(&original));
    // Recoloured and moved: moved with it.
    d.gels[0].translate(vec2(10., 0.) * (d.style.bond_length / 14.4));
    let moved = bounds(&d).unwrap();
    assert_ne!(Some(moved), bounds(&original));
    // A wider band is an edit: ChemDraw works the bounds out again.
    let mut e = original.clone();
    e.gels[0].band_color = [200, 0, 0];
    e.gels[0].lanes[0].bands[0].width *= 1.5;
    assert_eq!(bounds(&e), None);
}

#[test]
fn copy_as_helm_finds_a_disulfide_between_neighbouring_cysteines() {
    let lib = crate::monomers::Library::built_in();
    let ix = crate::helm_read::Index::new(&lib);
    for h in [
        "PEPTIDE1{A.C.C.G}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0",
        "PEPTIDE1{C.C}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$V2.0",
        // Unchanged: a disulfide two residues apart and insulin-style chains.
        "PEPTIDE1{C.G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0",
        "PEPTIDE1{G.C}|PEPTIDE2{C.A}$PEPTIDE1,PEPTIDE2,2:R3-1:R3$$$V2.0",
    ] {
        let d = crate::helm_build::structure(h, &lib).unwrap_or_else(|e| panic!("{h}: {e}"));
        let got = crate::helm_read::recognize(&d, &lib, &ix).unwrap_or_else(|e| panic!("{h}: {e}")).write();
        assert_eq!(got, h);
    }
    // A ring that is S–S inside one molecule (a 1,2-dithiolane) is not cut:
    // it is no biopolymer.
    let d = Doc::from_smiles("C1CSSC1CCCCC(=O)O").unwrap();
    assert!(crate::helm_read::recognize(&d, &lib, &ix).is_err());
}
