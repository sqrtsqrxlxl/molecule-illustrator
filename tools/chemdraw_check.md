# Conformance check against ChemDraw

This is the manual half of the round-7 conformance work (R7-3). The automatic half runs without a person:

- `src/tests_r7_3.rs` builds one small drawing per Bondpaper feature and checks that each survives Bondpaper's own CDXML and CDX.
- `tools/chemdraw_reverse.py` loads those files with ChemScript, the chemistry library that is installed with ChemDraw. It compares formula and molar mass and writes `docs/dev/chemdraw_check.md`.

ChemScript reads only the chemistry. Two things still need a person with ChemDraw:

1. Files authored in ChemDraw itself, for the object types that no installed sample contains (part 1).
2. A look at Bondpaper's files in the ChemDraw window (part 2).

Use a disposable ChemDraw session. Do not copy anything from the ChemDraw installation into the repository. Every fixture is drawn by hand.

## Running the automatic check

The automatic check needs Python 3.9 or 3.10, which are the versions ChemScript supports. It does not start ChemDraw and installs nothing.

```
set BONDPAPER_REVERSE_OUT=C:\temp\reverse_out
cargo test --release tests_r7_3::export_reverse_check_files
py -3.9 -I tools/chemdraw_reverse.py C:\temp\reverse_out docs/dev/chemdraw_check.md
```

The script exits with status 1 when a row fails. If ChemScript is installed somewhere other than the default folders, set `CHEMSCRIPT_LIB` to its `Lib` folder.

Rows marked "inconclusive" are the ones ChemScript cannot decide. It loads no structure that carries a bracket usage other than Multiple Group, even in the layout ChemDraw writes itself. Check those rows in part 2.

## Part 1: fixtures drawn in ChemDraw

Draw each item below in ChemDraw 23 with the ACS Document 1996 style. Keep each drawing small. Save every drawing twice into `tests/fixtures/chemdraw_authored/`: once as `<name>.cdxml` and once as `<name>.cdx`. Use exactly the names shown.

`tests/fixtures/chemdraw_authored/expected.tsv` lists what each file must read as. If your drawing has to differ, correct its row there.

`cargo test --release tests_r7_3` then checks every file present:

- it opens in Bondpaper;
- the atoms and bonds stored in the CDXML equal what is read;
- the counts and formula match `expected.tsv`;
- the `.cdx` and `.cdxml` of the same drawing read the same;
- both formats round-trip through Bondpaper's CDXML and CDX with nothing lost.

Files that are missing are skipped. Fixtures:

- `01_tlc_plate`: benzoic acid and, next to it, a TLC plate with 3 lanes and one or two spots per lane.
- `02_gel`: a gel (electrophoresis) plate with 4 lanes, one of them a marker lane with several bands.
- `03_stoichiometry`: acetic acid + ethanol → ethyl acetate + water (one arrow, one plus on each side). Select the reaction, run Analyze Stoichiometry, and type a mass for acetic acid.
- `04_spectrum`: open or import `tests/fixtures/spectra/ethyl_acetate_1h.jdx` as a spectrum in ChemDraw, then save.
- `05_rgroup_table`: benzene with an R1 substituent, plus an R-group (alternative group) box titled R1 with two members, methyl and chloro.
- `06_query`: pyridine whose nitrogen is an atom list of N and S. Give one ring bond the "Single or Double" query type.
- `07_enhanced_stereo`: L-alanine with a wedge at the stereocentre, assigned to enhanced-stereo group "or1".
- `08_mapped_reaction`: ethanol → acetaldehyde, with the three heavy atoms mapped 1, 2, 3 on both sides (manual mapping).
- `09_highlight_fill`: benzoic acid with a coloured ring fill (Colored Molecular Area) on the ring.
- `10_polymer_sru`: butane with brackets around the two middle carbons, bracket usage SRU, label n.
- `11_multiple_group`: ethanol in brackets with usage Multiple Group, repeat count 2.
- `12_multicenter`: benzene with chromium bound through a multicenter (η⁶) attachment to all six ring atoms.
- `13_variable_attachment`: toluene with a chlorine on a variable attachment that covers the three free ring positions next to and across from the methyl.
- `14_isotope_radical_ion`: four separate species: NH4⁺, Cl⁻, ¹³CH4, and a methyl radical ·CH3.
- `15_rotated_caption`: one caption, "rotated text", rotated by 30°.
- `16_stacked_labels`: 3-aminopropan-1-ol drawn as a three-carbon chain, with the NH2 label aligned Above and the OH label aligned Below.
- `17_shown_stereo`: L-alanine with Show Stereochemistry on, so that (S) appears at the stereocentre.
- `18_data_annotation`: acetic acid with attached data "pKa" = 4.76, plus an annotation on the structure.
- `19_two_pages`: Document Setup with 2 pages across and 1 down, and an icosane chain (20 carbons) that spans both pages.
- `20_arrows_orbitals`: six arrows (plain, equilibrium, retrosynthetic, curved electron-pushing, "no-go" crossed, resonance), a p orbital and a d orbital.

After you add files, run the tests. A failure names the file and the count or formula that differs. Decide whether Bondpaper or the row in `expected.tsv` is wrong. Fix the reader if Bondpaper misreads the file. Otherwise correct the row.

## Part 2: Bondpaper files in the ChemDraw window

Use the files that `export_reverse_check_files` wrote (see above). Their names match the feature names in `src/tests_r7_3.rs`. Open each `.cdxml` and each `.cdx` in ChemDraw and record the following:

1. **Opens cleanly**: no message saying the file is damaged, has unknown objects, or was partly read.
2. **Same chemistry**: select all and open the Analysis window. Formula and exact mass must match the "Bondpaper formula" column of `docs/dev/chemdraw_check.md`. For the "inconclusive" rows (polymer brackets), check that ChemDraw shows the bracket, its label and the SRU formula.
3. **Looks equivalent**: open the same file in Bondpaper at the same zoom, take a screenshot of both, and compare them. Check:
   - atom labels and their alignment;
   - wedges and hashes;
   - double-bond placement;
   - arrowheads;
   - caption position and rotation;
   - colours, ring fills and highlights;
   - brackets and their labels;
   - TLC plate, gel and spectrum frames;
   - page tiling.

   Differences in Bondpaper's own interface do not count. Only the drawing itself matters.

Record one row per file in the "Visual check in ChemDraw (manual)" section at the end of `docs/dev/chemdraw_check.md`. The script keeps that section when it regenerates the table. A row reads, for example:

```
| benzene.cdxml | yes | C6H6 / 78.11 | yes | |
```

Any "no" is a bug in Bondpaper's writer. Fix it with a regression test in `src/tests_r7_3.rs`, then run both checks again.
