use crate::model::Doc;

/// Renders every CDXML in `$SAMPLES` to `$OUT/<name>.png` at 150 dpi, falling
/// back to lower resolutions when a drawing is too large for one image.
#[test]
#[ignore]
fn render_samples() {
    let dir = std::env::var("SAMPLES").unwrap();
    let out = std::env::var("OUT").unwrap();
    let mut paths: Vec<_> = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().path()).collect();
    paths.sort();
    for p in paths {
        if p.extension().map(|x| x != "cdxml").unwrap_or(true) { continue }
        let s = std::fs::read_to_string(&p).unwrap();
        let name = p.file_stem().unwrap().to_string_lossy().to_string();
        match Doc::parse(&s, "cdxml") {
            Ok(d) => {
                // With $RESAVE set, also write Bondpaper's own CDXML of each
                // sample there, to open in ChemDraw for the reverse check.
                if let Ok(dir) = std::env::var("RESAVE") {
                    match crate::savefmt::encode(&d, "cdxml", true, "") {
                        Ok(b) => std::fs::write(format!("{dir}/{name}.cdxml"), b).unwrap(),
                        Err(e) => println!("{name}: resave {e}"),
                    }
                }
                // With $RESAVE_CDX set, also write Bondpaper's CDX of each
                // sample there.
                if let Ok(dir) = std::env::var("RESAVE_CDX") {
                    match crate::savefmt::encode(&d, "cdx", true, "") {
                        Ok(b) => std::fs::write(format!("{dir}/{name}.cdx"), b).unwrap(),
                        Err(e) => println!("{name}: resave cdx {e}"),
                    }
                }
                let mut last = String::new();
                let mut done = false;
                for dpi in [150, 100, 72, 48, 32, 24] {
                    let o = crate::imgexport::ImageOptions { dpi, ..Default::default() };
                    match crate::imgexport::export(&d, crate::imgexport::ImageFormat::Png, true, o) {
                        Ok(b) => {
                            std::fs::write(format!("{out}/{name}.png"), b).unwrap();
                            if dpi != 150 { println!("{name}: rendered at {dpi} dpi") }
                            done = true;
                            break;
                        }
                        Err(e) => last = e.to_string(),
                    }
                }
                if !done { println!("{name}: export {last}") }
            }
            Err(e) => println!("{name}: parse {e}"),
        }
    }
}
