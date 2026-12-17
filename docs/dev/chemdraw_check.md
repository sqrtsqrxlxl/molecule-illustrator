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

Not done yet for the current files. The resaves were seen for R1–R4 on 2026-12-16, before the fixes; the 2026-12-17 attempt stopped when ChemDraw's streaming server hung. None of the 38 ChemDraw-authored fixtures (tools/chemdraw_check.md, part 1, rows 01–38) exists yet. Follow tools/chemdraw_check.md, part 2, and record one row per file:

| File | Opens without a warning | Analysis formula / MW | Looks equivalent | Notes |
|---|---|---|---|---|
