# molecule-illustrator
I rewrote [Redacted] in Rust because why not

Thank you, Codex.

## Bondpaper

Bondpaper is a chemical structure editor for Windows, written in Rust. It aims to do what a professional chemistry drawing program does — the same tools, hotkeys and file formats — with its own interface.

What you can do with it:

- **Draw structures** with bonds of every common kind (single to quadruple, wedges, hashes, wavy, dative, aromatic), rings, chains and templates. Bonds snap to 15° and a fixed length, and new bonds zig-zag automatically.
- **Work from the keyboard.** Hover over an atom or bond and press a key: `o`, `n`, `c`… set the element, `1`–`3` set bond order, digits sprout groups. Help ▸ Keyboard Shortcuts lists them all.
- **Label atoms** with elements, abbreviations (Me, Ph, Boc, OMe…) or formulas (CO2Et, NHBoc), and expand them back to atoms.
- **Draw reactions** with arrows, electron-pushing arrows, conditions and Clean Up Reaction.
- **Check your chemistry:** valence warnings on the canvas, formula and mass, names (both ways), properties, NMR estimates and R/S labels.
- **Exchange files** with other chemistry software: CDX, CDXML, MOL/SDF, RXN, CML and SMILES, plus the system clipboard. Export SVG, PNG and PDF.

## Get started

You need Rust (via rustup) and the MSVC C++ build tools.

```powershell
.\build.ps1
.\target\release\bondpaper.exe
```

Open a sample with File ▸ Open Samples, or pass a file on the command line, e.g. `bondpaper.exe examples\aspirin.smi`.

## Documentation

- [User guide](docs/guide.md) — every tool, menu and shortcut. Also in the app under Help ▸ Contents (F1).
- [Feature coverage](docs/dev/parity.md) — what is done and what is still missing.

## Tests

```powershell
cargo test --release --locked
cargo clippy --release --all-targets --locked -- -D warnings
```

All tests use original examples; no proprietary installation or assets are needed.
