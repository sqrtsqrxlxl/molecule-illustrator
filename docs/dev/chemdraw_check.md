# Reverse check: Bondpaper files read by ChemDraw's engine

Everything above the manual section is written by tools/chemdraw_reverse.py; edit only
the manual section by hand. Each feature drawing in
src/tests_r7_3.rs (`features`) was saved by Bondpaper as CDXML and CDX and loaded with
ChemScript, the chemistry library installed with ChemDraw (C:\Program Files\RevvitySignalsSoftware\ChemDrawApplications\ChemScript\Lib).
Formula compares element counts (isotopes folded into their element, D and T as H);
molar mass is Bondpaper's / ChemScript's average mass and must agree within 0.05.
Drawings without structures get a methane probe, because ChemScript returns nothing
both for an empty file and for one it rejects. ChemScript reads the chemistry only:
the look of shapes, arrows and text is covered by the visual check in
tools/chemdraw_check.md.

Result: 88 files, 0 failed, 2 inconclusive (left to the manual check).

| File | Opens | Read as | Bondpaper formula | ChemScript formula | MW (Bondpaper / ChemScript) | Result | Note |
|---|---|---|---|---|---|---|---|
| benzene.cdxml | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| benzene.cdx | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| aspirin.cdxml | yes | structure | C9H8O4 | C9H8O4 | 180.16 / 180.16 | pass |  |
| aspirin.cdx | yes | structure | C9H8O4 | C9H8O4 | 180.16 / 180.16 | pass |  |
| naphthalene_indole.cdxml | yes | structure | C18H15N | C18H15N | 245.32 / 245.32 | pass |  |
| naphthalene_indole.cdx | yes | structure | C18H15N | C18H15N | 245.32 / 245.32 | pass |  |
| triple_cumulene.cdxml | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| triple_cumulene.cdx | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| charges.cdxml | yes | structure | CH7ClN2O2 | CH7ClN2O2 | 114.53 / 114.53 | pass |  |
| charges.cdx | yes | structure | CH7ClN2O2 | CH7ClN2O2 | 114.53 / 114.53 | pass |  |
| elements_ions.cdxml | yes | structure | AuCl2CuFeXe | AuCl2CuFeXe | 519.93 / 519.93 | pass |  |
| elements_ions.cdx | yes | structure | AuCl2CuFeXe | AuCl2CuFeXe | 519.93 / 519.93 | pass |  |
| isotopes.cdxml | yes | structure | C2H4BrClO | C2H4BrClO | 162.40 / 162.40 | pass |  |
| isotopes.cdx | yes | structure | C2H4BrClO | C2H4BrClO | 162.40 / 162.40 | pass |  |
| deuterium.cdxml | yes | structure | CH4O | CH4O | 35.06 / 35.06 | pass |  |
| deuterium.cdx | yes | structure | CH4O | CH4O | 35.06 / 35.06 | pass |  |
| radicals.cdxml | yes | structure | CH8FeNO | CH8FeNO | 105.93 / 105.93 | pass |  |
| radicals.cdx | yes | structure | CH8FeNO | CH8FeNO | 105.93 / 105.93 | pass |  |
| stereo_wedges.cdxml | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| stereo_wedges.cdx | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| ez_alkene.cdxml | yes | structure | C4H6O2 | C4H6O2 | 86.09 / 86.09 | pass |  |
| ez_alkene.cdx | yes | structure | C4H6O2 | C4H6O2 | 86.09 / 86.09 | pass |  |
| bicyclic_stereo.cdxml | yes | structure | C9H16 | C9H16 | 124.23 / 124.23 | pass |  |
| bicyclic_stereo.cdx | yes | structure | C9H16 | C9H16 | 124.23 / 124.23 | pass |  |
| shown_stereo.cdxml | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| shown_stereo.cdx | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| enhanced_stereo.cdxml | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| enhanced_stereo.cdx | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| nickname_labels.cdxml | yes | structure | C9H10O3 | C9H10O3 | 166.18 / 166.18 | pass |  |
| nickname_labels.cdx | yes | structure | C9H10O3 | C9H10O3 | 166.18 / 166.18 | pass |  |
| generic_r.cdxml | yes | structure | C6H12NR | C6H12NR | 98.17 / 98.17 | pass |  |
| generic_r.cdx | yes | structure | C6H12NR | C6H12NR | 98.17 / 98.17 | pass |  |
| query_list.cdxml | yes | structure | C5H5N | C5H5L | 79.10 / 65.09 | pass | element-list atom counted as L (as ChemDraw does) |
| query_list.cdx | yes | structure | C5H5N | C5H5L | 79.10 / 65.09 | pass | element-list atom counted as L (as ChemDraw does) |
| polymer_sru.cdxml | no | - | C4H10 | - | 58.12 / - | inconclusive | ChemScript loads no structure with a bracket usage other than Multiple Group, in any layout tried; check in ChemDraw |
| polymer_sru.cdx | no | - | C4H10 | - | 58.12 / - | inconclusive | ChemScript loads no structure with a bracket usage other than Multiple Group, in any layout tried; check in ChemDraw |
| multiple_group.cdxml | yes | structure | C4H12O2 | C4H12O2 | 92.14 / 92.14 | pass |  |
| multiple_group.cdx | yes | structure | C4H12O2 | C4H12O2 | 92.14 / 92.14 | pass |  |
| multicenter.cdxml | yes | structure | C6H6Cr | C6H6Cr | 130.11 / 130.11 | pass |  |
| multicenter.cdx | yes | structure | C6H6Cr | C6H6Cr | 130.11 / 130.11 | pass |  |
| colors_highlights_fill.cdxml | yes | structure | C6H6O | C6H6O | 94.11 / 94.11 | pass |  |
| colors_highlights_fill.cdx | yes | structure | C6H6O | C6H6O | 94.11 / 94.11 | pass |  |
| ring_circle.cdxml | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| ring_circle.cdx | yes | structure | C6H6 | C6H6 | 78.11 / 78.11 | pass |  |
| chemical_symbols.cdxml | yes | structure | CH6N | CH6N | 32.07 / 32.07 | pass |  |
| chemical_symbols.cdx | yes | structure | CH6N | CH6N | 32.07 / 32.07 | pass |  |
| rotated_caption.cdxml | yes | structure | C2H6O | C2H6O | 46.07 / 46.07 | pass |  |
| rotated_caption.cdx | yes | structure | C2H6O | C2H6O | 46.07 / 46.07 | pass |  |
| orbitals_shapes.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| orbitals_shapes.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| data_annotations.cdxml | yes | structure | C2H4O2 | C2H4O2 | 60.05 / 60.05 | pass |  |
| data_annotations.cdx | yes | structure | C2H4O2 | C2H4O2 | 60.05 / 60.05 | pass |  |
| tlc_plate.cdxml | yes | structure | C7H6O2 | C7H6O2 | 122.12 / 122.12 | pass |  |
| tlc_plate.cdx | yes | structure | C7H6O2 | C7H6O2 | 122.12 / 122.12 | pass |  |
| gel.cdxml | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| gel.cdx | yes | structure | C3H7NO2 | C3H7NO2 | 89.09 / 89.09 | pass |  |
| table.cdxml | yes | structure | CH4O | CH4O | 32.04 / 32.04 | pass |  |
| table.cdx | yes | structure | CH4O | CH4O | 32.04 / 32.04 | pass |  |
| two_pages.cdxml | yes | structure | C10H22 | C10H22 | 142.29 / 142.29 | pass |  |
| two_pages.cdx | yes | structure | C10H22 | C10H22 | 142.29 / 142.29 | pass |  |
| mapped_reaction.cdxml | yes | reaction | C4H10O2 | C4H10O2 | 90.12 / 90.12 | pass |  |
| mapped_reaction.cdx | yes | reaction | C4H10O2 | C4H10O2 | 90.12 / 90.12 | pass |  |
| reaction_cdxml.cdxml | yes | structure | C8H20O6 | C8H20O6 | 212.24 / 212.24 | pass |  |
| reaction_cdxml.cdx | yes | structure | C8H20O6 | C8H20O6 | 212.24 / 212.24 | pass |  |
| stoichiometry_grid.cdxml | yes | structure | C8H20O6 | C8H20O6 | 212.24 / 212.24 | pass |  |
| stoichiometry_grid.cdx | yes | structure | C8H20O6 | C8H20O6 | 212.24 / 212.24 | pass |  |
| reaction_steps.cdxml | yes | structure | C8H24O4 | C8H24O4 | 184.28 / 184.28 | pass |  |
| reaction_steps.cdx | yes | structure | C8H24O4 | C8H24O4 | 184.28 / 184.28 | pass |  |
| example_arrows.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_arrows.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_captions.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_captions.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_fills.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_fills.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_illustrations.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_illustrations.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| example_linked.cdxml | yes | structure | C8H24O4 | C8H24O4 | 184.28 / 184.28 | pass |  |
| example_linked.cdx | yes | structure | C8H24O4 | C8H24O4 | 184.28 / 184.28 | pass |  |
| example_numbered.cdxml | yes | structure | C7H6O2 | C7H6O2 | 122.12 / 122.12 | pass |  |
| example_numbered.cdx | yes | structure | C7H6O2 | C7H6O2 | 122.12 / 122.12 | pass |  |
| spectrum_1h.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| spectrum_1h.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| spectrum_ms.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| spectrum_ms.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| biodraw_cell.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| biodraw_cell.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| plasmid_map.cdxml | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |
| plasmid_map.cdx | yes | structure | CH4 | CH4 | 16.04 / 16.04 | pass | no structures: CH4 probe added |

## Visual check in ChemDraw (manual)

ChemDraw 23, checked by the lead in ChemDraw's own window. Sessions:

- 2026-12-16 (reverse check 1): the resaves of that day's build. It found R1–R4.
- 2026-12-17 (reverse check 2): the 36 Samples resaved by build c16e070, plus mapped_reaction.
- 2026-12-17 (round-10 resaves): built from 6becc24, compared side by side with the originals.
- 2026-12-17 (round-11 resaves): built from d498fd2, compared side by side with the originals, plus Bondpaper-written Document Properties files.
- 2026-12-18 (round 15, two short sessions 13:19–13:45, ChemDraw 23.0.1): HELM fixtures authored by Paste Special ▸ HELM, two Bondpaper biopolymer files opened, clipboard H1–H3, a partial screen check. Results in the table and in "Round 15" below. The same day, 15:17–15:37, Office protocol steps 1–5 in Word and PowerPoint (results in tools/ole_check.md).

Much of the 2026-12-17 time was lost when ChemDraw's streaming server hung, so tools/chemdraw_check.md part 2 is not complete. Still open: checklist B5 (the edited case), B7 (the CDX resaves), and C–G, apart from the 2026-12-18 items.

ChemDraw-authored fixtures (tools/chemdraw_check.md, part 1) present, each as .cdx and .cdxml: 33_document_properties, 36_page_definitions, 36_page_definitions_user, 41a_helm_dna, 41b_helm_rna (an RNA strand; not the user-monomer fixture), 41b_user_monomer, 41c_helm_peptide_bridges, 41d_helm_cyclic, 41e_helm_caps_repeat, 41f_display_per_residue, 41g_display_toggle_all, 41h_helm_inline_smiles, 43_helm_blob, 44_helm_modified_strand, and the text 42_chemdraw_helm.txt. `tests_r7_3` opens and round-trips each; 41a–41h, 43 and 44 are in ChemDraw's HELM monomer-graphics form, which Bondpaper reads as chains since R15-2 (`tests_r15_2` reads, copies against 42 and resaves them). `tests_r11_3` checks 33 property by property; `tests_r15_0` checks 36 (no PageDefinition, read as Center and written back without one) and 42 (6 of its 9 HELM pairs paste into Bondpaper as the same molecule both ways; Bondpaper's copy of the DNA, RNA, capped-repeat and modified-strand pastes equals ChemDraw's text).

The round-11 resaves (d498fd2) of Human Insulin, Cyclic Peptide, pBI Plasmid, Codon Triplets and Stereoisomerism are identical to the originals in the window. Apart from the two biopolymer files opened on 2026-12-18 (table), nothing built in rounds 12–14 has been opened there yet. Round 12 asks for these checks (file lists in the round-12 package reports):

- R12-2: ChemDraw 23's own CDX of the Samples read by Bondpaper and saved again as CDX: Human Insulin gel labels and leader arrows, pBI Plasmid marker leaders, the HIV Infections "CD4 / < 800" line break, the Carbon Hybridization arrow's source and target, the sequence display of Cyclic Peptide and Creatine Synthesis.
- R12-3 and R12-4: Human Insulin, Codon Triplets, pBI Plasmid, Cyclic Peptide and Condensation resaved as CDXML and CDX: plate outline and region arcs as in the original, no Bondpaper attributes left on the root, the gel or the residue properties, and nothing changes when ChemDraw saves them again.
- R12-W: the exported style sheets (.cds) apply with ChemDraw's values for the same preset, and the exported template sets (.ctp) open as template palettes with panes of the right size.
- R12-H1: ChemDraw accepts the HELM that Bondpaper copies (insulin, a cyclic peptide, `[ac]`/`[am]` caps), and ChemDraw's own Copy As HELM of Human Insulin and Cyclic Peptide pastes into Bondpaper with the same formula.
- R12-0: a caption whose line height ChemDraw's CDXML spells "3.90" keeps its spacing in a Bondpaper CDX.
- R12-H2: a Bondpaper-written disulfide peptide (H-Cys-Tyr-Phe-Gln-Asn-Cys-OH), a numbered cyclic peptide and a DNA strand (since R13-2 written with `SequenceType="DNA"` and no `AminoAcidTermini`; since R13-0 its labels are `dA`, `DNAC`, `DNAG`, `DNAT`, so the strand has its phosphates), each as CDXML and CDX: three-letter residue labels in a zig-zag row, the disulfide bracket, the visible N-terminal H, residue IDs where Bondpaper puts them, that ChemDraw's own Expand gives the disulfide, and that ChemDraw accepts residue nodes without `BeginAttach`/`EndAttach`/`ConnectionOrder`. Regenerate the files with `cargo test --release write_biopolymer_check_files -- --ignored --nocapture` and `BONDPAPER_CHECK_DIR` set.

Round 13 adds the checks below; apart from `dna_strand` (2026-12-18, table) nothing built in round 13 has been opened in ChemDraw yet. Write the files into one folder with `BONDPAPER_CHECK_DIR=<dir>` and `cargo test --release -- --ignored --exact tests_r12_h2::write_biopolymer_check_files tests_r13_3::write_r13_3_check_files tests_r13_0::write_r13_check_files`. `r13_check.txt` in that folder lists the formula and the Copy As HELM text of each drawing; for each file record whether it opens without a message, ChemDraw's Analysis formula, whether it looks the same as in Bondpaper, and whether ChemDraw treats it as a biopolymer (right-click a residue: is there a biopolymer menu, do Expand Label, Toggle Standard Amino Acid Style and Clean Up Biopolymer work?).

- R13-2, DNA and RNA in ChemDraw's form: `dna_strand`, `r13_dna_typed`, `r13_rna_typed`, `r13_dna_contracted` (CDXML and CDX). Each must show a nucleotide strand, not a peptide, with no amino-acid termini. Note the labels ChemDraw shows and what its own Expand gives; the formula must be the one in `r13_check.txt` (the 6-mer DNA is C58H74N23O33P5, the 4-mer RNA C38H48N15O26P3).
- R13-3, residues: `helm_ac_residues` (D-Ala, Aib, Cys, Nle with H and OH, C16H30N4O5S), `helm_ac_one_letter` (the same in the one-letter style, `SequenceType="Peptide1"`: is `a` D-Ala?), `d_ala_gly_ala` (compare the `D-Ala` label with ChemDraw's own Switch Amino Acid Stereo on Ala-Gly-Ala).
- R13-5, bridges: `r13_lactam` (H-Cys-Ala-Lys-Gly-Asp-OH with a Lys–Asp side-chain lactam, C18H30N6O7S) and `r13_side_chain_to_tail` (Lys side chain to the C terminus of Ala-Lys-Gly-Phe, C20H29N5O4): the bridge is drawn over the row and ChemDraw's Expand gives the same formula. `r13_unlinked_branches`: what ChemDraw draws with Show Unlinked Branches on, compared with Bondpaper's stub and dot.
- R13-5 in ChemDraw itself: draw a bond between two residues of a peptide (the Attachments dialog: its name, the points it offers, what it does with a chain-end point), and Contract Residues on a 6-mer DNA drawn with the HELM toolbar (does the phosphate go with the 3' or the 5' nucleotide, and which terminal groups?).
- R13-8: `r13_2d_spectrum` (a contour picture about 380 × 340 pt that selects and moves as one picture; save it in ChemDraw and note whether Bondpaper still opens it as a 2D spectrum), `r13_baseline_before_after` (the lower trace is flat at 0 away from the peaks at 200 and 520), `r13_drawing_page.cds` (open it: File ▸ Document Setup must show the fit-to-drawing page of New Document, not A4).
- HELM both ways: paste each HELM text of `r13_check.txt` into ChemDraw with Paste Special ▸ HELM (accepted, same formula?), and paste ChemDraw's Copy As HELM of Human Insulin, Cyclic Peptide and Vasopressin Peptides into Bondpaper (same formula as ChemDraw's Analysis?).

Round 14 adds the checks below; apart from `unknown_in_bridged_peptide` (2026-12-18, table) nothing built in round 14 has been opened in ChemDraw yet, and the round-12 and round-13 lists above are still open. Write the files into one folder with `BONDPAPER_CHECK_DIR=<dir>` and `cargo test --release -- --ignored --exact tests_r14_9::write_r14_check_files tests_r14_4::write_r14_4_check_files tests_r14_2::write_r14_2_check_files`. `r14_check.txt` (and `r14_2_check.txt` for the R14-2 files) lists the formula, the Copy As HELM text and what to look at for each drawing (all written as CDXML and CDX). Record the same four things as for round 13. Fixture 41 (below) should still be drawn first: it settles most of these questions at once.

- R14-0, caps and unknown labels: `r14_ac_peptide` (Ac-Ala-Gly-OH, C7H12N2O4: is `Ac` shown as the N-terminal group, and does ChemDraw's Copy As HELM give `[ac]`?) and `r14_unknown_label_resave` (a residue labelled `Zqv`, a name ChemDraw does not know, carrying the structure of Nle: does ChemDraw draw and expand it from the node's own structure, C11H21N3O4?).
- R14-3, HELM pastes: `r14_rna_contracted` (RNA pasted as a contracted strand, C29H37N13O18P2; compare with what ChemDraw's own Paste Special ▸ HELM of `RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0` draws: if ChemDraw draws atoms, set `helm_extra::STRANDS_AS_RESIDUES` to false), `r14_repeat` (six residues), `r14_unknown_monomer` (`?` between Ala and Gly: what does ChemDraw show for a residue with no structure, and its formula?), `r14_cyclic_dipeptide` (C5H8N2O2) and `r14_ke_bicycle` (C17H27N5O5): since R14-2 the second link between two bonded residues is written as a second bond between the two residue nodes, listed in both nodes' `BondOrdering`; does ChemDraw accept two bonds between the same two residues, and does it show the formula given (regenerate these files with the current build first)? `r14_thioether_bridge` (atoms): paste its CHEM HELM from `r14_check.txt` into ChemDraw: accepted, same formula C10H17N3O4S3?
- R14-4, document and user monomers: `r14_user_monomer` (H-Ala-BpIva-Gly-OH, C10H19N3O4; the definition rides in the private `BondpaperMonomers` attribute, so ChemDraw draws the residue from its node structure) and `r14_user_monomers.json` (load it in ChemDraw's Preferences ▸ Monomer Libraries: is the entry accepted and drawable?). `r14_merged_document_monomer` (H-Ala-Lys1-Gly-OH, C12H24N4O4, Lys1 made by Merge Side Chains): ChemDraw shows the `Lys1` label and its Expand gives the formula? In ChemDraw itself, draw a methyl on the Lys side chain of Ala-Lys-Gly and use Merge Sidechains: what label and monomer does ChemDraw make?
- R14-5, Monomers window: `r14_ga_bead` (G-A with a Bead at the C end, C5H9N2O2, HELM `PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0`): the Bead is a `GenericNickname` node, so what does ChemDraw draw, and does its Copy As HELM write the BLOB? Compare with a Bead placed from ChemDraw's HELM toolbar (where does ChemDraw keep the BLOB?). `r14_ome_rna_typed` (2'-O-methyl RNA, C32H43N13O18P2) and `r14_ps_rna_typed` (phosphorothioate RNA, C28H36N10O17P2S2): which labels ChemDraw shows for the `mR` and `sP` nucleotides and whether its Expand gives these formulas. In the HELM toolbar, note the L/D and α/β/γ filters and the RNA default sugar/base/phosphate controls, for comparison with Bondpaper's Monomers window.
- R14-2, biopolymer state in ChemDraw's form: `r14_lactam_side_chain_to_tail`, `r14_lactam_k_d`, `r14_head_to_side_chain` and `r14_disulfide` (does Expand Label join each bridge to the right side-chain atom, Lys Nε to the Ala C terminus and Lys Nε to the Asp side-chain C; formulas C13H23N5O4, C15H25N5O6, C14H23N5O6, C8H13N3O4S2; does Copy As HELM give the HELM in `r14_2_check.txt`?), `r14_cyclic_dipeptide` and `r14_adjacent_k_e` (does ChemDraw accept two bonds between the same two residues; C5H8N2O2 and C16H27N5O6?), `r14_line_break_after_3` and `r14_linear_peptide_wrap4` (do the rows look as saved; resave in ChemDraw and note whether it adds any attribute for the line break or Linear Peptide). When drawing fixture 41, make one lactam with ChemDraw's Attachments dialog and check that its residue nodes carry the side-chain connection point and `BondOrdering`.
- In ChemDraw's window only: Preferences ▸ Monomer Libraries and the Monomer Manager's create-from-structure steps (screenshots), and what ChemDraw does when an opened document's monomer clashes with an installed one.

Round 15 (2026-12-18 findings and the checks for the next session). Rebuild from the round-15 commit first; write the round-15 check files with `BONDPAPER_CHECK_DIR=<dir> <testbin> --ignored --exact tests_r15_3::write_r15_3_check_files` (plus the round-12 to round-14 writers above).

What the 2026-12-18 sessions found (lead, window):

- A1: Paste Special ▸ HELM draws peptides and strands as HELM monomer graphics (residue circles; sugar circle, phosphate diamond and base shape for nucleotides), repeats written out, `[ac]`/`[am]` as their own circles, an unknown BLOB or monomer as a separate box without its link. So strands paste as residues (`helm_extra::STRANDS_AS_RESIDUES` stays on), but in a form Bondpaper neither reads as a chain nor writes yet.
- A2: ChemDraw canonicalises Copy As HELM (`5:R3-4:R3`; a cyclic peptide rotated to start at L). Same molecule; Bondpaper does not copy this ordering.
- B1–B3 (X6 fails): Bondpaper's text-label `dna_strand` and `unknown_in_bridged_peptide` open without a message, but ChemDraw's Copy As HELM gives CHEM or inline-SMILES monomers (D-Ala loses its stereo, `?` is an empty inline monomer). ChemDraw's own text-label Cyclic Peptide sample does the same, so the gap is the monomer-graphics form, not the labels.
- H1: ChemDraw's copy (CDX, MDLCT, EMF, SMILES, no text) did not paste into Bondpaper. Cause found in round 15: the window library turns Ctrl+V into a paste only when the clipboard has text, and then drops the key. Fixed by `crate::paste_key` (unverified in the window). The report also names the Paste button; Edit ▸ Paste calls the same clipboard reader directly and no cause was found for it in code (a ChemDraw CDX on the clipboard goes to the Change Settings question in an empty document), so check it separately and note the status line and any message. H2 (plain SMILES into Bondpaper) and H3 (Bondpaper's copy into ChemDraw, after its Change Settings question) pass.
- F (partial, 1456 × 819 logical): welcome panel, palette, atom bar, status bar and the Monomers window render cleanly; the Structure menu is very tall and its Biopolymer submenu opens off the menu's top edge (open).
- D7: ChemDraw 23 has no Page Definition command (layout is in File ▸ Document Settings ▸ Layout) and fixture 36 carries no `PageDefinition`; closed in round 15.

The round-15 to round-17 lists of checks for the next session are folded into the round-19 checklist below.

Round 19 (checklist for the next session, minimal first; backlog 19 §5 order). It supersedes the round-18 list: the same checks, with the inline-node question (R19-1) first. Nothing built in rounds 15 to 20 has been opened in ChemDraw or Office yet. Use the R24 files (folder below) for every step; the round-20, R21-1, R22-1 and R23-1 additions are listed after the regenerate line.

Before starting: the user starts ChemDraw (agents never touch its streaming player). Build `target/release/bondpaper.exe` from the commit that holds R24-0 (an older exe predates the source). Register Bondpaper for Office from the user's own command prompt (`bondpaper --register`), not from a shell of Claude's desktop app, and restart Word and PowerPoint (tools/ole_check.md step 1). Agents and tests never register.

The check files are in `C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r24_check`, written from the R24-0 source by every check-file writer listed below (rounds 12 to 23), with the same file names as `r23_check` (which has the same names as `r22_check` plus the R23-1 files, `r23_1_*`). `index.txt` there lists every file with its formula, Copy As HELM, whether the CDXML is in ChemDraw 23's monomer-node form, and whether the CDX twin reads the same (each file read back in a fresh session):

- R16-1 (`r16_check.txt`): `dna_strand`, `peptide_dala_bridge`, `gapmer_lna_moe`, `blob_chain`, `user_monomer_chain`.
- R16-3 (`r16_3_check.txt`): `r16_3_41g_toggled`, `r16_3_per_residue`.
- R16-5 (`r16_5_check.txt`): `unknown_in_chain` (A-?-G, text-label form), `mixed_forms`, `page_definitions_31x12`, and the pictures `labels_object.emf`, `labels_export.emf`, `labels_export.wmf`.
- Verify-16 (`verify16_index.txt`, one `.txt` per file): `pasted_<fixture>` for every HELM of fixture 42 (41a, 41b_helm_rna, 41b_user_monomer, 41c, 41d, 41e, 41h, 43, 44), `display_ala_three_letter_id`, `private_attributes.txt`, and `emf/` (Office pictures of four Samples and a pasted fixture-44 strand, `emf_check.txt`).
- R17-1 (`r17_1_check.txt`): `pasted_41h_helm_inline_smiles`, `inline_nme_ala`, `inline_methyl_on_ile`.
- R18-1 (`r18_1_index.txt`): protecting groups drawn on typed residue labels, each one inline residue: `r18_1_AKA_Boc_at1_d`, `r18_1_FKLKA_Boc_at3_d`, `r18_1_AKA_Fmoc_at1`, `r18_1_ADA_tBu_at1`, `r18_1_AEA_Bn_at1`, `r18_1_ACA_Trt_at1`.
- R18-2 (`r18_2_check.txt`): `cyclic_inline_nme_leu`, `cyclic_methyl_on_ala`, `cyclic_rna_2`, `cyclic_dna_4`; one `Cyclic` bond each.
- Verify-18: `gapmer20`, `aka_boc_d_ends`, and `v18_<name>` for each protected or cyclic HELM paste of `tests_verify18::pasted`.

Regenerate (fresh folder, then the index): `BONDPAPER_CHECK_DIR=<dir> OUT_BIO=<dir> OUT_EMF=<dir>/emf cargo test --release -- --ignored --exact <writer>` for, in this order, `tests_r12_h2::write_biopolymer_check_files`, `tests_r13_3::write_r13_3_check_files`, `tests_r13_0::write_r13_check_files`, `tests_r14_9::write_r14_check_files`, `tests_r14_4::write_r14_4_check_files`, `tests_r14_2::write_r14_2_check_files`, `tests_r15_3::write_r15_3_check_files`, `tests_verify16::write_verify16_files` (then rename its `index.txt` to `verify16_index.txt`), `tests_r16_1::write_r16_check_files`, `tests_r16_3::write_r16_3_check_files`, `tests_r16_5::write_r16_5_check_files`, `tests_r17_1::write_r17_1_check_files`, `tests_r18_1::write_r18_1_check_files`, `tests_r18_2::write_r18_2_check_files`, `tests_verify18::write_verify18_check_files`, `tests_r20_1::write_r20_1_check_files`, `tests_verify20::write_verify20_check_files`, `tests_r21_1::write_r21_1_check_files`, `tests_r22_1_chains::write_r22_1_check_files` and `tests_r23_1::write_r23_1_check_files`; then `tests_verify17::write_r17_check_index`. Round 20 adds: `r20_1_<ring>_expanded` (.cdxml/.cdx/.mol; each AC macrocycle, disulfide, lactam and cyclic strand after Expand Residues, `r20_1_want.tsv` gives the InChI), `r20_1_refused_APG_Boc` and `r20_1_refused_AGP_Ac` (a group on a mid-chain Pro: the Pro is written as its label text, so ChemDraw should show the label with no structure; `index.txt` gives no formula for them), and `v20_<name>` / `v20_<name>_expanded` (`v20_want.tsv`): the cyclic decapeptide cyclo(V-K-L-dF-P)2, chains with an inline trans-4-hydroxycyclohexyl-L-alanine (`hcha_chain`, `hcha_capped` Ac-Hcha-G-dA-NH2, `cyclic_hcha`, `disulfide_hcha`), pasted and expanded. In the window: the expanded rings have no stretched bond, Analysis gives the formula of `index.txt`, Copy As InChI equals the want file, and the Hcha ring is drawn trans. R21-1 adds (`r21_1_want.tsv`: file, InChI, Bondpaper's labels): the X9 chains `r21_1_x9_GL_NMeLeu_am`, `r21_1_x9_ac_NMeAla_F_NMeLeu_am` and `r21_1_x9_ac_G_Hcha_am` (pasted from HELM, `[am]` right after an inline residue; since R22-1 written in the monomer-node form with `ac`/`am` cap nodes linked to the inline node, as `v20_hcha_capped`), and the X10 sheet `r21_1_stereo_sheet` with each case alone as `r21_1_<name>` (.cdxml/.cdx/.mol): methyl p-tolyl sulfoxide (R), esomeprazole (S), armodafinil (R), Ellman's sulfinamide (S), Andersen's ester, a sulfoximine (R), PAMP oxide (S), a phosphinate ester (R), a phosphate triester drawn with the wedge+hash pair (R), cyclophosphamide (S), a sulfonium (S), a free phosphinic acid (R since R22-1, as ChemScript labels it), and DMSO (no label). In the window: Show Stereochemistry gives the labels of `r21_1_want.tsv` and no ambiguous-stereo warning; on the X9 chains Copy As HELM ends in `.[am]` and Analysis gives the formula of `index.txt` (C15H30N4O3 for `G.L.[NMeLeu].[am]`). R22-1 adds (`r22_1_want.tsv`: file, InChI, Copy As HELM): the X9b chains of inline residues only (`r22_1_x9b_NMeAla_NMeLeu`, `r22_1_x9b_Hcha_NMeLeu`, `r22_1_x9b_NMeAla_NMeLeu_am`; drawn as atoms, since R23-1 saved as inline and cap monomer nodes only), and the X9c capped chains in the monomer-node form with `ac`/`am` cap nodes (`r22_1_x9c_ac_Hcha_G`, `r22_1_x9c_L_NMeGln_am`). In the window: ChemDraw accepts the cap nodes linked to inline nodes (no warning, no label shown as text), and its Copy As HELM of the X9b files gives the same two- or three-unit chain. R23-1 adds (`r23_1_want.tsv`: file, InChI, Copy As HELM) the X9d chains of inline residues only, pasted and saved as monomer nodes only: `r23_1_x9d_NMeAla_NMeLeu`, `_Hcha_NMeLeu`, `_NMeAla_NMeLeu_Hcha`, `_NMeAla_NMeLeu_am`, `_ac_NMeAla_NMeLeu_am`, `_NMeAla_NMeGln`, and one inline residue between both caps `_ac_NMeGln_am`, `_ac_Hcha_am`, `_ac_NMeAla_am`. In the window: no warning, every residue a monomer (no atoms), Analysis and Copy As HELM as `index.txt`; compare with `45_inline_only` (window step 6). For the R22-1 stereo items (no new files): a pasted or opened `C[P@H]c1ccccc1` (H drawn as an atom with the wedge) shows (R); a crowded sulfoximine such as `[2H]C([2H])([2H])[S@@](=O)(=NC([2H])([2H])[2H])C(C)(C)C` saved as molfile/CDXML shows (S); in a DNA/RNA strand ChemDraw does not flag the phosphodiester P as a stereocentre.

ChemScript (ChemDraw 23.0.1's own chemistry library; a proxy, not the window), verify-19: `py -3.9 -I tools/cs_check.py <r19_check>` reads all 96 files (48 CDXML and their CDX twins) with `index.txt`'s formula, 0 mismatches; since R19-1 every inline node Bondpaper writes holds the residue's structure (round 18: 46 mismatches). ChemScript's InChI of the exports of `tests_verify19` (Copy As SMILES, Molfile V2000/V3000, CDXML and CDX of the pasted, expanded and contracted drawings, 450 files) equals the InChI of the HELM's own build, except one case: in the monomer-node CDXML/CDX of a nucleotide strand, ChemScript leaves each sugar's C1' (the base's carbon) undefined. It does the same with ChemDraw's own fixtures 41a and 41b, so step 4 asks what ChemDraw's Analysis and Copy As InChI say. ChemDraw's own 41h inline node still has no structure inside; step 1 asks whether ChemDraw shows Bondpaper's inline nodes without the red "can't interpret" warning and whether Analysis counts them. Verify-20 (`C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r20_check`, 110 CDXML and their CDX twins): `tools/cs_check.py` 220 files, 0 mismatches; ChemScript's InChI of `r20_1_want.tsv` (51 files) and `v20_want.tsv` (20 files) all equal; of the verify-19 exports 450 files, 20 differ, the same C1' strand rows as above; of the verify-20 session exports (`tests_verify20`: ring cis/trans, inositols, sulfoxides, deuterated drugs, (Z)-tamoxifen, and the peptides above, 240 files) 0 differ. R21-1 (`C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r21_check`, 127 CDXML and their CDX twins): `tools/cs_check.py` 254 files, 0 mismatches. `tools/cs_cip.py` (ChemScript's `DetectAtomStereoCIP`) on the 53 hand cases of `tests_r21_1::CIP_CASES`: 0 differences from the molfiles and from the SMILES. R22-1 (`C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r22_check`, 132 CDXML and their CDX twins): `tools/cs_check.py` 264 files, 0 mismatches; `tools/cs_cip.py` (now also on Bondpaper's own Copy As SMILES) on the 88 hand cases (`CIP_CASES` and `tests_r22_1::CIP_CASES_R22`), the 13-case r21 stereo sheet, the 1500 round-21 fuzz cases and 3000 R22 fuzz cases: 0 differences. R23 (`C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r23_check`, 145 CDXML and their CDX twins; against `r22_check` only `index.txt`, the three `r22_1_x9b_*` files, now in the monomer-node form, and the new `r23_1_*` files differ): `tools/cs_check.py` 282 files, 0 mismatches; `tools/cs_cip.py` on the 88 hand cases, the 13-case r21 stereo sheet and the whole sheet, 1000 round-21 fuzz cases and 2000 R22 fuzz cases: 0 differences. Review-23: the folder regenerated after the review's fixes is byte-identical apart from the timestamp in `r14_user_monomers.json`; `tools/cs_check.py` 282 files, 0 mismatches; 34 random chains of N-alkyl amino acids that the review's fuzz saved as monomer nodes (68 CDXML and CDX files, scratch only): 0 mismatches. R24-0 (`C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/r24_check`, regenerated in the order above after the R24-0 performance work): byte-identical to `r23_check` apart from the timestamp in `r14_user_monomers.json` (365 files); `tools/cs_check.py` 282 files, 0 mismatches.

1. X6f, the inline node (2 min; decides R19-1). Open `inline_nme_ala.cdxml`, then `aka_boc_d_ends.cdxml`. Record any red box or warning on the inline residue and the Analysis formula: C9H17N3O4 and C17H32N4O6 expected (ChemScript reads both so since R19-1). Right-click the inline residue ▸ Expand Label: are the atoms there? Copy As HELM. If ChemDraw still warns, switch `inline_node::DOCUMENT_MONOMER` on and recheck.
2. E4/E1, the commonest Office action (4 min, tools/ole_check.md 10–11). Bondpaper: copy caffeine and `NC(=O)c1ccc(Cl)nc1`. Word: plain Ctrl+V gives a Bondpaper Drawing object (not a PNG); PowerPoint: Ctrl+V gives the object (not an XML text box). Labels sit on their atoms at 100 % and when enlarged; also insert `labels_object.emf`, `labels_export.emf` and `labels_export.wmf` as pictures.
3. H1 (1 min). ChemDraw Ctrl+C on Aspirin, Bondpaper Ctrl+V: an editable aspirin, C9H8O4 (and Edit ▸ Paste from the menu). Bondpaper → ChemDraw still works (H3).
4. X6/X3 and N-layout, library nodes only (5 min). Open `pasted_41c_helm_peptide_bridges.cdxml`, `pasted_44_helm_modified_strand.cdxml`, `gapmer_lna_moe.cdxml`, `gapmer20.cdxml`, `dna_strand.cdx`, `blob_chain.cdxml` and `user_monomer_chain.cdxml`. Check: no message; drawn as HELM monomer graphics; Copy As HELM equals `index.txt` (41c may come back as `5:R3-4:R3`); the Analysis formula is equal; no label overlaps another. On `dna_strand.cdx` also note Copy As InChI: does its `/t` layer define every sugar C1' (ChemScript leaves them `?`, for ChemDraw's 41a too)? Save 41c from ChemDraw as `45_bondpaper_resaved_41c` (.cdx and .cdxml). Open `r16_3_per_residue.cdxml`: the style and ID are on Ala only.
5. R16-5 (2 min). Paste Special ▸ HELM `PEPTIDE1{(A.G)'2-4'}$$$$V2.0` and `PEPTIDE1{A.?.G}$$$$V2.0`: any message, what is drawn, Copy As HELM; add both lines to `42_chemdraw_helm.txt`. Open `unknown_in_chain.cdxml`.
6. Protected and mixed chains (4 min). Open `r18_1_AKA_Fmoc_at1.cdxml`, `r18_1_ACA_Trt_at1.cdxml`, `v18_fully_protected.cdxml` and `pasted_41h_helm_inline_smiles.cdxml`; check as in step 1. Open `mixed_forms.cdxml`. Fixture 41c → Edit Label one residue to a nickname → save `45_mixed_chain` → Copy As HELM. On 41c, draw a Boc on Lys, then Copy As HELM; save as `45_boc_lys`. Does ChemDraw keep Lys(Boc) in the chain, and with what node?
7. The rest of Office (5 min). E2 (Ctrl+S while editing, then close: a new picture), E3 (context menu "Bondpaper Drawing 对象"), E5 (the title on reopen), then tools/ole_check.md 6 (two objects), 7 (crash/detach), 8 (stale registration); 9 (unregister) is the user's call.
8. Drag and drop (3 min). Bondpaper → Word/PowerPoint, ChemDraw → Bondpaper, Bondpaper → ChemDraw, tab → tab.
9. Rings (3 min, R18-2). Open `cyclic_inline_nme_leu.cdxml`, `v18_cyclic_boc_d_nme.cdxml`, `cyclic_rna_2.cdxml` and `cyclic_dna_4.cdx`: one ring, the closure drawn, Copy As HELM as in `index.txt`, the formula of `index.txt`.
10. Full fixture 41 (5 min). With the HELM toolbar: Linear Peptide, an Alt+Enter line break, a one-letter chain, NH2/COOH termini, a Lys–Asp lactam from the Attachments dialog, a cyclic dipeptide, Show Bonds off → `41_biopolymers`.
11. A9 and screen F (3 min). Merge Sidechains on Ala-Lys(Me)-Gly → `41i_merged`; open a document whose carried monomer clashes with an installed symbol. Then at 1366 × 768 / 150 %: the Structure menu and Biopolymer submenu, Monomer Manager, Preferences ▸ Monomer Libraries, Biomolecule Editor; the "Register for me" warning when Bondpaper runs from Claude's shell.
12. Exchange B (5 min). Bondpaper's `.cds`/`.ctp` exports (File ▸ Open, do not install); the CDX resaves of Human Insulin, pBI Plasmid and Cyclic Peptide; `page_definitions_31x12` (31 × 12 in Document Settings ▸ Layout).
13. When time allows. With the HELM toolbar, a peptide with a CHEM linker (e.g. PEG) → `45_chem_linker` (unblocks R19-2), and a cyclic peptide with one N-methyl residue (paste the HELM) → `45_cyclic_inline`. Then fixtures 31, 32, 25, 39, 40, then 01–30, 34, 35, 37, 38.

Record the results in the table below, in the tools/ole_check.md table (rows 10–14 are empty), as fixtures in `tests/fixtures/chemdraw_authored/` (with `expected.tsv` rows) and in a window-session note in docs/dev/notes.md.

Fixtures still to author (Part 1 of tools/chemdraw_check.md), in this order:

- `41_biopolymers` drawn with the HELM toolbar (not pasted): a lactam made in the Attachments dialog, a cyclic dipeptide, one chain with Linear Peptide on, one with a line break, one in one-letter style, NH2/COOH termini on one chain.
- 41b additions: a monomer drawn in Create Monomer… and one made by Merge Sidechains (in one document).
- A Bead placed on a chain from the HELM toolbar (43 was pasted and lost the link), and an LNA/MOE gapmer typed with the RNA defaults (44 was pasted).
- `42_chemdraw_helm.txt`: add Copy As HELM of Human Insulin, Cyclic Peptide and Vasopressin Peptides.
- 36 again if 31 × 12 pages and 0.5 in margins were not intended (the file reads that way, not 3 × 2 pages with a 2 cm left margin; since R16-5 Bondpaper reads and keeps the 31 × 12 the file has).
- From the round-19 checklist: `45_bondpaper_resaved_41c` (step 4), the two new lines of `42_chemdraw_helm.txt` (step 5), `45_mixed_chain` and `45_boc_lys` (step 6), `41_biopolymers` (step 10), `41i_merged` (step 11), `45_chem_linker` and `45_cyclic_inline` (step 13).
- Then 31, 32, 25, 39, 40, and 01–30.

"Not recorded" means that column was not noted in that session.

| File | Opens without a warning | Analysis formula / MW | Looks equivalent | Notes |
|---|---|---|---|---|
| Alcohol Metabolism (c16e070 resave) | not recorded | not recorded | yes | R1 fixed: structures and text are above the gradient background. R2 fixed: the drawing stays on its page and "Excess ethanol…" fits. |
| example_illustrations (c16e070) | yes, no "objects will not fit" prompt | not recorded | yes | R2 fixed: a new drawing two pages wide. |
| Carbon Hybridization (c16e070 resave) | not recorded | not recorded | yes | R3 fixed: no red warning boxes. The caption overlaps are also in the original. |
| Stereoisomerism (c16e070 resave) | not recorded | not recorded | yes, except the footer | R3 fixed: Newman front bonds present, no boxed atoms, axial and planar chirality clean. R5: α, β, Δ, Λ, ξ were written as Unicode instead of Symbol-font runs; fixed in round 11 (R11-2); the d498fd2 resave matches the original. |
| Text size (c16e070 resaves) | — | — | yes | R4 fixed. |
| mapped_reaction.cdx and .cdxml | not recorded | not recorded | yes | R6: the CDX atom-map tags 0x0c08/0x0c09 were swapped; fixed in 0612c02. Saved again from ChemDraw as CDXML, both keep the map pairs 2→5, 3→6, 4→7. |
| Citric Acid Cycle (6becc24 resave) | not recorded | not recorded | yes | R7: the legend captions were squeezed (LineHeight="auto" was dropped and the document's CaptionLineHeight applied instead). Fixed in 6becc24; now identical. |
| Cyclic Peptide (6becc24 resave) | not recorded | not recorded | no | R8: the ring-closure bond (Connectivity="Cyclic") is routed through the phenyl instead of around the residues. The cause was residue `<chemicalproperty>` elements written with the whole molecule as basis, IsActive="no" and no Name. Fixed in round 11 (R11-L); the d498fd2 resave matches the original. |
| Human Insulin (6becc24 resave) | not recorded | not recorded | no | R9: the gel axis shows "log(Mass/kDa)" linear 1.00–6.00, and the bands are dots labelled "2.30" and so on. The gel was written in Bondpaper's vocabulary instead of ChemDraw's. Fixed in round 11; the d498fd2 resave matches the original. |
| pBI Plasmid (6becc24 resave) | not recorded | not recorded | yes, except the label font | R10: the plasmid marker labels change from Times New Roman to Arial. Fixed in round 11 (R11-2); the d498fd2 resave matches the original. |
| Pituitary Hormones (6becc24 resave) | not recorded | not recorded | yes | Labels, residue boxes and stereo match. |
| Vasopressin Peptides (6becc24 resave) | not recorded | not recorded | yes | The table, sequences and pictures match. |
| PTEN Pathway (6becc24 resave) | not recorded | not recorded | yes | |
| Solid-phase Peptide Synthesis (6becc24 resave) | not recorded | not recorded | yes | |
| Endocrine System (6becc24 resave) | not recorded | not recorded | yes | |
| Human Insulin, Cyclic Peptide, pBI Plasmid, Stereoisomerism (d498fd2 resaves) | not recorded | not recorded | yes | Identical to the originals: the R5, R8, R9 and R10 fixes are confirmed in the window. |
| Codon Triplets (d498fd2 resave) | not recorded | not recorded | yes | The offset plasmid regions are identical. |
| Document Properties written by Bondpaper (CDX and CDXML) | yes | — | yes | Every type and rule, negative and tiny numbers, & < > " é ° list correctly in File ▸ Document Properties. ChemDraw blocks Save on an empty Required value (Edit / Cancel) and saves silently with an empty Recommended one; Bondpaper does the same since 6ca22b5. |
| dna_strand (round-14 build, Bondpaper text-label DNA: dA, DNAC, DNAG, DNAT) | yes | not recorded | no | 2026-12-18 B1: small text labels on a zig-zag, unlike ChemDraw's own strand; Copy As HELM gives four CHEM monomers (inline SMILES) linked R1–R2, not `RNA1{[dR](A)P…}`. X6 fails. |
| unknown_in_bridged_peptide (round-14 build, H-D-Ala-?-Aib-Cys-Gly-Cys-OH with a Cys–Cys bridge) | yes | not recorded | yes (text labels) | 2026-12-18 B2: ChemDraw sees PEPTIDE1 and the 4:R3-6:R3 bridge, but every residue is an inline-SMILES monomer (D-Ala without stereo, Cys/Gly not mapped), `?` an empty inline monomer. |
| Cyclic Peptide (ChemDraw's own Sample, control) | yes | — | — | 2026-12-18 B3: its Copy As HELM is CHEM1…CHEM10 inline-SMILES monomers too: ChemDraw does not map text-label residues to library monomers. |
| Clipboard ChemDraw → Bondpaper (Aspirin) | — | — | no | 2026-12-18 H1: Ctrl+V and the Paste button did nothing (no text on ChemDraw's clipboard). Ctrl+V fixed in round 15 (`paste_key`); Edit ▸ Paste has no known cause; both to check again. H2: SMILES text pastes (C9H8O4). |
| Clipboard Bondpaper → ChemDraw (Aspirin) | — | — | yes | 2026-12-18 H3: editable aspirin after ChemDraw's Change Settings question. Bondpaper's Office notice showed exactly once. |
