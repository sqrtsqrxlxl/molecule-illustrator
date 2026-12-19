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
- `21_fills_shadows`: an oval Filled, an oval Shaded, a rounded rectangle Shaded with Shadow, a Faded box, and a block (hollow, wide-shaft) arrow.
- `22_orbital_palette`: one of each item of the Orbitals palette (s, σ, sp lobe, p, sp³ lobe twice, dxy, dz² twice), drawn Open, Shaded and Solid.
- `23_arcs_brackets`: a 90°, a 180° and a 270° arc, a single square bracket, a single round bracket, a single curly bracket, a dagger and a double dagger.
- `24_wrapped_caption`: one caption narrowed with its right handle until it wraps onto 3 lines, and a second caption rotated by 45°.
- `25_charge_symbols`: an uncharged N with a ⊕ symbol attached, a charged atom showing its circled charge symbol, and a lone pair.
- `26_poster`: File ▸ Document Settings ▸ Layout set to Poster, 2 × 2 pages, with overlap and trim marks on.
- `27_written_labels`: captions KMnO4 and NaIO4; atom labels "CO2H" right-justified, "OH" and "HO", D and T, "NH" Stacked Below, and three atoms with label display Center, Left and Right.
- `28_perspective_highlight`: adamantane with Show Perspective on, two atoms and one bond highlighted.
- `29_mapped_reaction_cdx`: the drawing of `08_mapped_reaction`, saved **only** as `.cdx` (it confirms the CDX map tags).
- `30_property_positions`: ethanol with its Formula and Molecular Weight properties shown, one positioned Absolute and one Offset.
- `31_nickname_stereo`: Boc-L-Ala-L-Ser-OMe drawn with the residue nicknames Ala and Ser, one of them expanded and one not, and beside it acetate drawn as CH3 with a CO2⁻ nickname.
- `32_reaction_schemes`: a two-step scheme A → B → C with reagents above and below both arrows, plus one arrow that has only a product, with Reaction Interpretation on.
- `33_document_properties`: File ▸ Document Properties with one property of each type (String, Whole Number, Decimal) and each rule (Required, Recommended, Optional).
- `34_annotated_objects`: a rectangle and a group, each with Annotate entries (Name, Description), and (E)-but-2-ene with its E/Z indicator shown.
- `35_elliptical_arc`: two arc arrows drawn on a flattened ellipse, one of 90° and one of 180°.
- `36_page_definitions` (present): ChemDraw 23 has no File ▸ Page Definition; page layout is File ▸ Document Settings ▸ Layout. The file is set to Pages, `36_page_definitions_user` (present) to Poster. Neither carries a `PageDefinition`. The saved `36_page_definitions` reads 31 pages across × 12 down with 0.5 in margins, not the 3 × 2 pages and 2 cm left margin intended: if that was not on purpose, save it again and check WidthPages, HeightPages and PrintMargins in the CDXML.
- `37_gel_markers`: a gel with 3 lanes, one of them a marker lane, with band values shown.
- `38_plasmid_markers`: a plasmid map with 3 markers, one marker label dragged to a new angle.
- `41_biopolymers` (still owed; the HELM documents `41a_helm_dna`, `41b_helm_rna`, `41c_helm_peptide_bridges`, `41d_helm_cyclic`, `41e_helm_caps_repeat`, `41f_display_per_residue`, `41g_display_toggle_all` and `41h_helm_inline_smiles`, made with Paste Special ▸ HELM, are present and have rows in `expected.tsv`): with the HELM monomer toolbar, in one document: a 6-mer DNA, a 6-mer RNA, the peptide H-Cys-D-Ala-Aib-Lys-Asp-Cys-OH with a Cys–Cys disulfide and a Lys–Asp lactam, and a head-to-tail cyclic pentapeptide. Show residue IDs and residue blocks on one chain. Still missing from the 41a–41h set: a lactam made in the Attachments dialog, a cyclic dipeptide, one chain with Linear Peptide on and one with a line break (Alt+Enter), one chain in one-letter style, and NH2/COOH termini on one chain; draw these with the toolbar, not by HELM paste.
- `41b_user_monomer` (present: MeAib copied to the User library and saved as version 2, plus an unknown `BpZq`): a monomer drawn from scratch in Create Monomer… and one made by Merge Sidechains are still owed.
- `43_helm_blob` and `44_helm_modified_strand` (present): a peptide with a Bead, and an LNA/MOE/2'-F strand, both by HELM paste. A Bead placed on a chain from the HELM toolbar and an LNA/MOE gapmer typed with the RNA defaults (not pasted) are still owed.
- `42_chemdraw_helm.txt` (text, not a drawing; present for the HELM documents): Edit ▸ Copy As ▸ HELM of each pasted HELM, one per line (fixture, HELM pasted, HELM copied back). Still owed: the lines for Human Insulin, Cyclic Peptide and Vasopressin Peptides (the text-label Samples copy as CHEM monomers, so note that) and for `41_biopolymers`.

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
