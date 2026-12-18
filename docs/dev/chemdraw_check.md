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

Much of the 2026-12-17 time was lost when ChemDraw's streaming server hung, so tools/chemdraw_check.md part 2 is not complete. Still open: checklist B5 (the edited case), B7 (the CDX resaves), and C–G.

ChemDraw-authored fixtures (tools/chemdraw_check.md, part 1: rows 01–38, the round-13 drawings 41 and 41b, and the HELM text 42): 1 of the 41 is present, 33_document_properties (.cdx and .cdxml). `tests_r7_3` and `tests_r11_3` check it property by property.

The round-11 resaves (d498fd2) of Human Insulin, Cyclic Peptide, pBI Plasmid, Codon Triplets and Stereoisomerism are identical to the originals in the window. Nothing built in round 12 has been opened there yet. Round 12 asks for these checks (file lists in the round-12 package reports):

- R12-2: ChemDraw 23's own CDX of the Samples read by Bondpaper and saved again as CDX: Human Insulin gel labels and leader arrows, pBI Plasmid marker leaders, the HIV Infections "CD4 / < 800" line break, the Carbon Hybridization arrow's source and target, the sequence display of Cyclic Peptide and Creatine Synthesis.
- R12-3 and R12-4: Human Insulin, Codon Triplets, pBI Plasmid, Cyclic Peptide and Condensation resaved as CDXML and CDX: plate outline and region arcs as in the original, no Bondpaper attributes left on the root, the gel or the residue properties, and nothing changes when ChemDraw saves them again.
- R12-W: the exported style sheets (.cds) apply with ChemDraw's values for the same preset, and the exported template sets (.ctp) open as template palettes with panes of the right size.
- R12-H1: ChemDraw accepts the HELM that Bondpaper copies (insulin, a cyclic peptide, `[ac]`/`[am]` caps), and ChemDraw's own Copy As HELM of Human Insulin and Cyclic Peptide pastes into Bondpaper with the same formula.
- R12-0: a caption whose line height ChemDraw's CDXML spells "3.90" keeps its spacing in a Bondpaper CDX.
- R12-H2: a Bondpaper-written disulfide peptide (H-Cys-Tyr-Phe-Gln-Asn-Cys-OH), a numbered cyclic peptide and a DNA strand (since R13-2 written with `SequenceType="DNA"` and no `AminoAcidTermini`; since R13-0 its labels are `dA`, `DNAC`, `DNAG`, `DNAT`, so the strand has its phosphates), each as CDXML and CDX: three-letter residue labels in a zig-zag row, the disulfide bracket, the visible N-terminal H, residue IDs where Bondpaper puts them, that ChemDraw's own Expand gives the disulfide, and that ChemDraw accepts residue nodes without `BeginAttach`/`EndAttach`/`ConnectionOrder`. Regenerate the files with `cargo test --release write_biopolymer_check_files -- --ignored --nocapture` and `BONDPAPER_CHECK_DIR` set.

Round 13 adds the checks below; nothing built in round 13 has been opened in ChemDraw yet. Write the files into one folder with `BONDPAPER_CHECK_DIR=<dir>` and `cargo test --release -- --ignored --exact tests_r12_h2::write_biopolymer_check_files tests_r13_3::write_r13_3_check_files tests_r13_0::write_r13_check_files`. `r13_check.txt` in that folder lists the formula and the Copy As HELM text of each drawing; for each file record whether it opens without a message, ChemDraw's Analysis formula, whether it looks the same as in Bondpaper, and whether ChemDraw treats it as a biopolymer (right-click a residue: is there a biopolymer menu, do Expand Label, Toggle Standard Amino Acid Style and Clean Up Biopolymer work?).

- R13-2, DNA and RNA in ChemDraw's form: `dna_strand`, `r13_dna_typed`, `r13_rna_typed`, `r13_dna_contracted` (CDXML and CDX). Each must show a nucleotide strand, not a peptide, with no amino-acid termini. Note the labels ChemDraw shows and what its own Expand gives; the formula must be the one in `r13_check.txt` (the 6-mer DNA is C58H74N23O33P5, the 4-mer RNA C38H48N15O26P3).
- R13-3, residues: `helm_ac_residues` (D-Ala, Aib, Cys, Nle with H and OH, C16H30N4O5S), `helm_ac_one_letter` (the same in the one-letter style, `SequenceType="Peptide1"`: is `a` D-Ala?), `d_ala_gly_ala` (compare the `D-Ala` label with ChemDraw's own Switch Amino Acid Stereo on Ala-Gly-Ala).
- R13-5, bridges: `r13_lactam` (H-Cys-Ala-Lys-Gly-Asp-OH with a Lys–Asp side-chain lactam, C18H30N6O7S) and `r13_side_chain_to_tail` (Lys side chain to the C terminus of Ala-Lys-Gly-Phe, C20H29N5O4): the bridge is drawn over the row and ChemDraw's Expand gives the same formula. `r13_unlinked_branches`: what ChemDraw draws with Show Unlinked Branches on, compared with Bondpaper's stub and dot.
- R13-5 in ChemDraw itself: draw a bond between two residues of a peptide (the Attachments dialog: its name, the points it offers, what it does with a chain-end point), and Contract Residues on a 6-mer DNA drawn with the HELM toolbar (does the phosphate go with the 3' or the 5' nucleotide, and which terminal groups?).
- R13-8: `r13_2d_spectrum` (a contour picture about 380 × 340 pt that selects and moves as one picture; save it in ChemDraw and note whether Bondpaper still opens it as a 2D spectrum), `r13_baseline_before_after` (the lower trace is flat at 0 away from the peaks at 200 and 520), `r13_drawing_page.cds` (open it: File ▸ Document Setup must show the fit-to-drawing page of New Document, not A4).
- HELM both ways: paste each HELM text of `r13_check.txt` into ChemDraw with Paste Special ▸ HELM (accepted, same formula?), and paste ChemDraw's Copy As HELM of Human Insulin, Cyclic Peptide and Vasopressin Peptides into Bondpaper (same formula as ChemDraw's Analysis?).

Round 14 adds the checks below; nothing built in round 14 has been opened in ChemDraw yet, and the round-12 and round-13 lists above are still open. Write the files into one folder with `BONDPAPER_CHECK_DIR=<dir>` and `cargo test --release -- --ignored --exact tests_r14_9::write_r14_check_files tests_r14_4::write_r14_4_check_files tests_r14_2::write_r14_2_check_files`. `r14_check.txt` (and `r14_2_check.txt` for the R14-2 files) lists the formula, the Copy As HELM text and what to look at for each drawing (all written as CDXML and CDX). Record the same four things as for round 13. Fixture 41 (below) should still be drawn first: it settles most of these questions at once.

- R14-0, caps and unknown labels: `r14_ac_peptide` (Ac-Ala-Gly-OH, C7H12N2O4: is `Ac` shown as the N-terminal group, and does ChemDraw's Copy As HELM give `[ac]`?) and `r14_unknown_label_resave` (a residue labelled `Zqv`, a name ChemDraw does not know, carrying the structure of Nle: does ChemDraw draw and expand it from the node's own structure, C11H21N3O4?).
- R14-3, HELM pastes: `r14_rna_contracted` (RNA pasted as a contracted strand, C29H37N13O18P2; compare with what ChemDraw's own Paste Special ▸ HELM of `RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0` draws: if ChemDraw draws atoms, set `helm_extra::STRANDS_AS_RESIDUES` to false), `r14_repeat` (six residues), `r14_unknown_monomer` (`?` between Ala and Gly: what does ChemDraw show for a residue with no structure, and its formula?), `r14_cyclic_dipeptide` (C5H8N2O2) and `r14_ke_bicycle` (C17H27N5O5): since R14-2 the second link between two bonded residues is written as a second bond between the two residue nodes, listed in both nodes' `BondOrdering`; does ChemDraw accept two bonds between the same two residues, and does it show the formula given (regenerate these files with the current build first)? `r14_thioether_bridge` (atoms): paste its CHEM HELM from `r14_check.txt` into ChemDraw: accepted, same formula C10H17N3O4S3?
- R14-4, document and user monomers: `r14_user_monomer` (H-Ala-BpIva-Gly-OH, C10H19N3O4; the definition rides in the private `BondpaperMonomers` attribute, so ChemDraw draws the residue from its node structure) and `r14_user_monomers.json` (load it in ChemDraw's Preferences ▸ Monomer Libraries: is the entry accepted and drawable?). `r14_merged_document_monomer` (H-Ala-Lys1-Gly-OH, C12H24N4O4, Lys1 made by Merge Side Chains): ChemDraw shows the `Lys1` label and its Expand gives the formula? In ChemDraw itself, draw a methyl on the Lys side chain of Ala-Lys-Gly and use Merge Sidechains: what label and monomer does ChemDraw make?
- R14-5, Monomers window: `r14_ga_bead` (G-A with a Bead at the C end, C5H9N2O2, HELM `PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0`): the Bead is a `GenericNickname` node, so what does ChemDraw draw, and does its Copy As HELM write the BLOB? Compare with a Bead placed from ChemDraw's HELM toolbar (where does ChemDraw keep the BLOB?). `r14_ome_rna_typed` (2'-O-methyl RNA, C32H43N13O18P2) and `r14_ps_rna_typed` (phosphorothioate RNA, C28H36N10O17P2S2): which labels ChemDraw shows for the `mR` and `sP` nucleotides and whether its Expand gives these formulas. In the HELM toolbar, note the L/D and α/β/γ filters and the RNA default sugar/base/phosphate controls, for comparison with Bondpaper's Monomers window.
- R14-2, biopolymer state in ChemDraw's form: `r14_lactam_side_chain_to_tail`, `r14_lactam_k_d`, `r14_head_to_side_chain` and `r14_disulfide` (does Expand Label join each bridge to the right side-chain atom, Lys Nε to the Ala C terminus and Lys Nε to the Asp side-chain C; formulas C13H23N5O4, C15H25N5O6, C14H23N5O6, C8H13N3O4S2; does Copy As HELM give the HELM in `r14_2_check.txt`?), `r14_cyclic_dipeptide` and `r14_adjacent_k_e` (does ChemDraw accept two bonds between the same two residues; C5H8N2O2 and C16H27N5O6?), `r14_line_break_after_3` and `r14_linear_peptide_wrap4` (do the rows look as saved; resave in ChemDraw and note whether it adds any attribute for the line break or Linear Peptide). When drawing fixture 41, make one lactam with ChemDraw's Attachments dialog and check that its residue nodes carry the side-chain connection point and `BondOrdering`.
- In ChemDraw's window only: Preferences ▸ Monomer Libraries and the Monomer Manager's create-from-structure steps (screenshots), and what ChemDraw does when an opened document's monomer clashes with an installed one.

Fixtures to author in ChemDraw for round 13 (Part 1 of tools/chemdraw_check.md), in this order:

- `41_biopolymers` (.cdx and .cdxml), drawn with the HELM toolbar in one document: a 6-mer DNA, a 6-mer RNA, `H-Cys-D-Ala-Aib-Lys-Asp-Cys-OH` with a Cys–Cys disulfide and a Lys–Asp lactam, and a head-to-tail cyclic pentapeptide; residue IDs and blocks shown on one chain. It settles ChemDraw's nucleotide labels and termini, the `D-Ala` label, the bridge form and the display attributes.
- `41b_user_monomer` (.cdx and .cdxml): a document that uses one monomer created in ChemDraw's Monomer Manager, to learn how ChemDraw keeps a document's own monomers.
- `42_chemdraw_helm.txt`: ChemDraw's Copy As HELM of Human Insulin, Cyclic Peptide, Vasopressin Peptides and each chain of fixture 41, one per line.
- Then 36 (page definitions), 31, 32, 25, 39 and 40.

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
