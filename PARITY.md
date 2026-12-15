# Feature compatibility tracker

Reference baseline is [Redacted] 23.0.1.10 on Windows and the installed 443-page User Guide. Page ranges below refer to its printed numbers. The guide describes multiple product tiers. Availability in the running edition has not been established. This is a working inventory by capability, not a claim of exhaustive command coverage.

| Guide pages | Area | Implemented and tested in part | Remaining work |
|---|---|---|---|
| 13–33 | Documents and page layout | Multiple tabs, drag and drop, new, open, save, save as, dirty prompts, pan, zoom, fit, single-page PDF layout | Pages, rulers, tables, print and page setup |
| 34–68 | Settings | Grid, snapping, element colors, document style | Persist settings, custom hotkeys and palettes, per-object styles and document presets |
| 69–86 | Keyboard | Hover atom labels, charge and bond edits, ring fusion, rectangular and lasso selection | Nickname expansions, gesture parity, modified shortcuts and key configuration |
| 87–131 | Structures | Nine bond styles, elements and charges, 3–8 member rings, chains, multiline captions with range formatting and alignment, nine arrow styles with editable arcs, vector shapes, filled polygons with editable points, opacity and illustration order, bracket pairs, two-color orbitals, basic 2D relaxation and valence checks | Typeface choice, tab stops, advanced text layout, variable attachments, freehand paths, gradients, semantic brackets, advanced cleanup, warning explanations |
| 132–182 | Biological illustration and sequences | — | Biological drawing objects, peptide and nucleic acid sequences, monomer libraries and HELM |
| 183–208 | Advanced drawing | Move, rotate, mirror, temporary indices and persistent draggable atom numbering, attachment markers, parallel reaction steps, atom pairs, bond changes, balance, mass and yield estimates, limiting reagents, purity, solution concentration, linked yields, generated fragments, local template libraries, hover previews, rename, removal, import and export | Perspective, fragmentation, template folders and categories, mapping across entire pathways, branched material flows and product-specific yields |
| 209–219 | Nomenclature | — | Structure to name, reverse conversion and dictionary editing |
| 220–253 | Chemical analysis | Formula, elemental percentages and average molar mass by component, isotope labels, exact mass, nominal isotope distributions and wedge display | Stereochemical assignment, isotope fine structure, 3D, TLC, NMR and annotations |
| 254–303 | Automation | — | Office integration, table synchronization, combinatorial libraries and scripting |
| 304–348 | Queries | R and N/O list display | Atom and bond query attributes, lists, polymers, alternative groups, query mapping and SDF expansion |
| 349–365 | Exchange | Project JSON, limited CDX / CDXML / MOL / SDF / RXN / reaction SMILES, SVG, PNG and PDF output, image copying, internal clipboard and SMILES text copy | Full-fidelity round trips, system clipboard formats, OLE, additional raster formats and more formats |
| 366–381 | Interpretation | Searchable periodic table with all 118 elements, 3,352 isotope entries, fixed and automatic hydrogen counts, expansion and collapse, singlet, doublet and triplet states | Database-specific rules, coordination chemistry, complex valences, isotope uncertainties and property models |
| 382–426 | Integrations | — | Add-in interfaces and authorized service integrations |
| 427–443 | Tutorials | — | Reproduce guide workflows as end-to-end acceptance tests |

## Verification boundary

* Current tests use original synthetic examples only. No vendor artwork, binaries, templates or sample files are needed. Most file tests exercise the Rust reader and writer together. For examples/mapped.smi, RDKit 2026.09.3 also read both exported RXN and reaction SMILES with all atom maps and bond orders intact. The Rust reader reproduced the change report from RDKit's V2000 RXN. They do not prove that the reference application accepts every export.
* The editor handles small 2D structures. Text styling, annotation semantics, stereochemical interpretation and non-default hydrogen counts can be lost in exchanges. Use a new export path and retain the original.
* Formula and mass apply to the entire drawing, including both sides of an arrow. Review the diagram and implicit hydrogens independently.
* Test new functionality against synthetic fixtures, then check the matching installed-app workflow with a disposable document. Record discrepancies before treating a feature as equivalent.



