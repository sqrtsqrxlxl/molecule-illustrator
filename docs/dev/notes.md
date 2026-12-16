# Developer and agent notes

Working notes for whoever (human or coding agent) changes the code. The top-level README.md is for people trying the program: keep it short and do not add per-feature detail there.

## Where documentation goes

- **docs/guide.md:** the user guide. Describe each new tool, menu item or shortcut here, under the matching section. Help ▸ Contents renders this file (`src/shell.rs`, `help_html`), so keep it to plain headings, paragraphs, `- ` lists and fenced code.
- **docs/dev/parity.md:** feature coverage against the reference program, plus remaining gaps. Update your rows when behavior changes.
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
- `insert.rs`: where an inserted or pasted foreign drawing lands (every object moves together, coordinates stay inside the ±1e6 `.bond` limit). `chrom_lanes.rs`: lane picking and shifting shared by TLC plates and gels.
