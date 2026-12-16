//! R6-4: critical constants and Henry's law constant in the Chemical
//! Properties window, including the Report caption.
use crate::chemprops::chem_props;
use crate::model::Doc;

fn rows(smi: &str) -> Vec<(&'static str, String)> {
    chem_props(&Doc::from_smiles(smi).unwrap()).unwrap().rows()
}
fn row(smi: &str, key: &str) -> String {
    rows(smi).into_iter().find(|r| r.0 == key).unwrap_or_else(|| panic!("{key}")).1
}
fn number(s: &str) -> f64 {
    s.split_whitespace().next().unwrap().parse().unwrap()
}

#[test]
fn benzene_critical_constants_in_window() {
    let tc = number(&row("c1ccccc1", "Critical temperature (Joback)"));
    let pc = number(&row("c1ccccc1", "Critical pressure (Joback)"));
    let vc = number(&row("c1ccccc1", "Critical volume (Joback)"));
    assert!((555. ..=575.).contains(&tc), "{tc}");
    assert!((46. ..=50.).contains(&pc), "{pc}");
    assert!((250. ..=265.).contains(&vc), "{vc}");
    assert!(row("c1ccccc1", "Critical temperature (Joback)").contains("°C"));
    assert!(row("c1ccccc1", "Critical volume (Joback)").ends_with("cm³/mol"));
}

#[test]
fn ethanol_henry_constant_in_window() {
    let p = chem_props(&Doc::from_smiles("CCO").unwrap()).unwrap();
    let h = p.henry.as_ref().unwrap();
    // Literature 5.0e-6 atm·m³/mol, log H = −5.30.
    assert!((h.log_h() + 5.30).abs() < 0.5, "{}", h.log_h());
    let text = row("CCO", "Henry's law constant (bond contributions)");
    assert!(text.contains("estimate") && text.contains("atm·m³/mol"), "{text}");
}

#[test]
fn outside_the_tables_gives_reasons() {
    // Tetramethylsilane: no Joback group, no bond value.
    for key in [
        "Critical temperature (Joback)",
        "Critical pressure (Joback)",
        "Critical volume (Joback)",
        "Henry's law constant (bond contributions)",
    ] {
        let v = row("C[Si](C)(C)C", key);
        assert!(v.starts_with("not available (") && v.contains("Si"), "{key}: {v}");
    }
    // Chloroform: Joback covers it, the bond table does not.
    assert!(!row("ClC(Cl)Cl", "Critical temperature (Joback)").starts_with("not available"));
    assert!(row("ClC(Cl)Cl", "Henry's law constant (bond contributions)").contains("halogens"));
    // No bare "not available" without a reason anywhere in the window.
    for smi in ["CCO", "c1ccccc1", "C[Si](C)(C)C", "ClC(Cl)Cl", "C", "CC(C)=N"] {
        for (k, v) in rows(smi) {
            assert!(v != "not available", "{smi} {k}");
        }
    }
}

#[test]
fn report_caption_carries_new_rows() {
    let mut e = crate::editor::Editor {
        doc: Doc::from_smiles("c1ccccc1").unwrap(),
        ..Default::default()
    };
    let p = chem_props(&e.doc).unwrap();
    e.properties_report(&p);
    let text = &e.doc.notes.last().unwrap().1;
    assert!(text.contains("Critical pressure (Joback): 47."), "{text}");
    assert!(text.contains("Henry's law constant (bond contributions): "));
}
