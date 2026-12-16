# Developer and agent notes

Working notes for whoever (human or coding agent) changes the code. The top-level README.md is for people trying the program: keep it short and do not add per-feature detail there.

## Where documentation goes

- **docs/guide.md:** the user guide. Describe each new tool, menu item or shortcut here, under the matching section. Help ▸ Contents renders this file (`src/shell.rs`, `help_html`), so keep it to plain headings, paragraphs, `- ` lists and fenced code.
- **docs/dev/parity.md:** feature coverage against the reference program, plus remaining gaps. Update your rows when behavior changes.
- **docs/dev/scope.md:** what Bondpaper deliberately does not replicate, and why. Linked from parity.md.
- **docs/dev/notes.md** (this file): conventions and architecture.
- **README.md:** only changes when the project's headline capabilities or build steps change.

## Conventions

- Goal: the reference program's features and behaviors, but with Bondpaper's own interface. Never copy its artwork, icons or documentation text; describe behavior in your own words.
- `Tool`, `Cmd`, `commands::TABLE` rows, and `Doc`/`Atom`/`BondMeta` fields are add-only. Each new field gets `#[serde(default)]` so old `.bond` files in `examples/` still load.
- Put new logic in a new module, and keep edits to shared files (main.rs, editor.rs, model.rs, render.rs) small.
- Tests go in the module's own `#[cfg(test)] mod tests` or in `src/tests_<area>.rs`, not in `src/tests.rs`. `src/tests_review.rs` holds the randomized consistency test; extend it when you add tools or commands.
- Keep each file's line endings: some are CRLF (model.rs, render.rs, style.rs, analysis.rs, among others).
- Before committing, both of these must pass: `cargo test --release` and `cargo clippy --release --all-targets -- -D warnings`.
- Git may report "dubious ownership" for this checkout. Use `git -c safe.directory=*` on each command instead of changing global config.

## Architecture in brief

- `model.rs`: the `Doc` data model (atoms, bonds, `bond_meta`, captions, figures, arrows, groups, symbols and more).
- `render.rs` and `bonds.rs`: build a list of `Mark`s that both the canvas and the SVG/PDF/PNG exporters draw.
- `editor.rs`: tools, gestures and canvas interaction.
- `hotkeys.rs`: the hotspot key tables.
- `commands.rs`, `menus.rs` and `context_menu.rs`: the command table, menu bar and right-click menus.
- `files.rs`, `cdx.rs`, `exchange.rs`, `clipboard.rs` and `v3000.rs`: file formats and the clipboard.
- `savefmt.rs`: File ▸ Save in place and Save As by extension (`encode` is the one writer table). `toolhelp.rs`: one-line gesture help per tool for tooltips, the status bar and the empty canvas; give every new tool an entry there. `atombar.rs`: the element row under the menu bar.
- `migrate.rs`: ChemDraw style sheet and template import, imported template sets, View ▸ Templates strips and File ▸ ChemDraw Items. `docprops.rs`: typed Document Properties and the required-property check in `save_native`. `welcome.rs`: the Theme preference, Help ▸ Getting Started (the "## Getting started" section of docs/guide.md, so keep that heading) and the welcome panel.
- `cdxml_compat.rs`: tolerant reading of real ChemDraw documents (R6-1). `normalize` rewrites the CDXML text before parsing (drops superseded graphics, turns legacy arrow graphics into arrows, reverses tail-only arrows, flattens table cells and stacks pages); `Skipped` counts what was left out for the status line; also embedded pictures, stored reaction steps (`Doc::schemes`), ColoredMolecularArea and `repair` of invalid values. `Doc::xml_report` returns the drawing with that count. Corpus test: `tests_r6_1.rs` (skips when ChemDraw is not installed).
- `name_style.rs`: the retained-name style of generated names ("acetic acid", not "ethanoic acid"; R6-3), applied in `prefs::style_name` unless Fully systematic names is on, with the inverse tables `iupac::parse` uses. `iupac::name` itself stays systematic, so compare display names through `style_name`.
- `bioshapes.rs` and `plasmid.rs`: ChemDraw BioDraw objects (R6-5). Both are `Figure`s whose frame (`center`, `x`, `y`) is the object's axes, with `Figure::bio` holding what they are, so selection, moving, rotating, flipping, recolouring, grouping and undo need nothing new; `figures::paths`/`marks` hand off to `bioshapes::paths`/`marks`. Lengths are stored in CDXML points and scaled by the frame. Unknown attributes are kept in `extra` and written back; `plasmid::inside` stops the generic reader from also reading a map's captions and curves. `residue_keys.rs`: the AA1/DNA/RNA hotkey tables (`hotkeys::Table::residues`), tried before the Atom table when the hotspot atom is a sequence residue.
- `insert.rs`: where an inserted or pasted foreign drawing lands (every object moves together, coordinates stay inside the ±1e6 `.bond` limit). `chrom_lanes.rs`: lane picking and shifting shared by TLC plates and gels.
- `jcamp.rs`: JCAMP-DX reader and writer (records, AFFN/ASDF decoding with the DIF Y check, NTUPLES). `spectrum.rs`: the spectrum object. A spectrum is a rectangle `Figure` with `spectrum: Some(..)`, so selection, moving, resizing, copy and undo are the figure's; `spectrum::marks` draws it, `layout` maps data to the frame, and `to_cdxml`/`from_cdxml`/`read_links` handle the `<spectrum>` element (peak atom ids are written as index + 2 like atom ids). Peak-atom links are atom indices kept up to date by `atom_removed` (called from `Doc::remove`), `remap` (copy, paste, duplicate) and `prune` (`Editor::change`, file validation). The Assign peaks tool acts on release (`spectrum::release` in the canvas release chain), not in `gesture`. `cif.rs`: CIF/mmCIF import into `Atom.z`. `splitter.rs`: View ▸ Add Splitter; the editor's own zoom/pan are the active view's, the other view's are kept in `Split::other` and swapped in to draw it (with `split.passive` set so the passive pane does not open editors or accept drops).
- `nicknames.rs`: the built-in nickname table in sections (`SECTIONS`, `group`, `aliases`) and the user table. `nickname_import.rs`: Import ChemDraw Nicknames (one CDXML per nickname, `ConnectionOrder` gives the order of the `*` points) and `acyl_end`, the rule that caps an unused second attachment with OH. When you add a built-in, write the SMILES from chemical knowledge; `tests_r6_2.rs` compares it with the installed ChemDraw file of the same name when ChemDraw is present.
- `cdx.rs` property numbers were checked against the CDX in the installed ChemDraw `.ctp` files (round-6 review): CDXPoint3D is stored x, y, z, and arrowheads are 0x0a2f type, 0x0a30 centre size, 0x0a31 width, 0x0a35/0x0a36 head/tail, 0x0a37 fill. Bondpaper now writes a private `#bondpaper-cdx` mark on the document; CDX without it that has private properties or 3D points stored z, y, x is read as an older Bondpaper file (`legacy_bondpaper`, `LEGACY_PROPS`). `tests_r6_review.rs` holds the round-6 review tests: installed-corpus counts, paste and Save in place of each Sample, mutation fuzz of the readers, and frame-time bounds.
