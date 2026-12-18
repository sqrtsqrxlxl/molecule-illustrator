# Scope

Bondpaper aims to give ChemDraw's drawing, chemistry, biopolymer and document features with its own interface. It reads and writes ChemDraw's CDXML and CDX files, including the documents that ship with ChemDraw. The items under "Not replicated" are deliberately left out. Each one is either ChemDraw's interface rather than a feature, part of another product or service, operating-system integration, or an obsolete format. The tracker in [parity.md](parity.md) lists what is implemented and what is still owed.

## Not replicated

### ChemDraw's own interface

- Docking panels, XML toolbar customisation and the Window ▸ Cascade / Tile commands.
- The exact layout of ChemDraw's palettes, toolbars and dialogs.

Bondpaper has its own palette, toolbars and dialogs. The goal is the same capability, not the same window chrome. The two-view Splitter is an exception because it is a working feature (comparing distant parts of one document), so Bondpaper has it as View ▸ Add Splitter.

### Other products, cloud services and scripting hosts

- Add-ins, Signals, Dropbox and ChemDraw+.
- ChemScript and its Ctrl+Alt+R runner.
- DB HotLink and Chem3D HotLink (launching Chem3D). ChemDraw's own 3D Preview window is covered: View ▸ 3D Preview (R9-6).

These belong to other products or to online services. Bondpaper is a standalone editor and does not host scripts or plug-ins.

### Operating-system integration

- Quick Look and Explorer thumbnails.
- In-place (in-frame) activation inside Office: Bondpaper's OLE server (R7-5) edits embedded drawings in its own window.
- Drag-out scraps.

These are services of the platform, not drawing features. Embedding itself is covered: "Bondpaper Drawing" is an OLE local server registered per user on request (Insert ▸ Object, double-click to edit, Update, embedded-object copies), and the metafile round trip still works for pictures pasted before registration. What is left out is in-frame editing, where the container hosts the server's tools inside its own window.

### Obsolete and unrelated formats

- SKC, TGF, CT, MSM, SMD and CHM.
- SLN and 3MF.

These formats are no longer in common use or are meant for 3D printing.

### 3D query

- 3D query constraints, Add 3D Property (pharmacophore points) and Augmented Clean Up.

These exist to build queries for 3D database searches. Bondpaper does not search databases.

## In scope, partly covered

These are ChemDraw features Bondpaper owes. Since round 12 the goal has no small-molecule qualifier, so biopolymer tooling and writing ChemDraw's style sheets and templates are in scope.

### Biopolymers and HELM

Delivered:

- The Sequence dialog, FASTA paste, and bead and full-atom sequences for peptides, DNA and RNA.
- Monomer libraries (R12-H1, R13-3): Bondpaper's own natural set of 53 hand-written monomers (the 20 amino acids, their 19 D forms, Aib, Nle, caps, sugars, phosphate, bases and two linkers), then, read only at run time, the monomer files of an installed ChemDraw and a fixed user file `monomers.json`.
- Full HELM 2.0 copy and paste (R12-H1, R13-3, R13-5): Edit ▸ Paste Special ▸ HELM pastes a peptide whose monomers can all be residues as a contracted residue chain (termini, ring closure, R3–R3 cross-links), as ChemDraw does, and draws every atom of RNA, DNA, CHEM linkers, inline-SMILES monomers and branched or otherwise linked HELM. Edit ▸ Copy As ▸ HELM and HELM (Natural Analog) recognise library monomers by graph matching and write chains, branches and connections, including a disulfide between neighbouring cysteines (R12-0), from full structures and from contracted peptide chains and DNA/RNA strands alike.
- Biopolymer editing residue by residue (R12-H2, R13-5): the Monomer tool and Monomers window, typed sequences, insert, delete and replace, cyclisation, bridges between any two free attachment points through the Attachments window (disulfide, lactam, ester, thioester, side chain to tail), Expand and Contract Residues for peptides and for DNA and RNA strands, Biopolymer Clean Up and the residue display settings (Show Unlinked Branches included), written in ChemDraw's sequence form (`SequenceType` `Peptide3`/`Peptide1` for peptides with `AminoAcidTermini`, `DNA` or `RNA` for strands without it, R13-2). A typed or edited strand carries its phosphates: `dA` then `DNAC`, `DNAG` … (R13-0). R13-3: any library peptide monomer as a residue (D forms, Aib, Nle, the installed Signals and Pistoia monomers), HELM paste as residues, Switch Amino Acid Stereo, One-Letter Amino Acid Codes and Replace Current Monomer. R13-4: the residue right-click menu (Biopolymer ▸), Biopolymer Display in Document Settings and Object Settings (per-sequence settings), Show Bonds, Linear Peptide, Select Biopolymer Backbone, Merge Side Chains With Residue and Alt+Enter line breaks.
- The Biomolecule Editor (R13-7): HELM, sequence text and residue list of the selected biopolymer, edited in any of them and applied in one undo step.

Still open:

- The Monomer Manager with Preferences ▸ Monomer Libraries, document monomers, BLOB monomers and RNA defaults (R13-6; a first attempt was not merged in round 13).
- The limits of the editing: the attachment points of a bridge are kept in a private attribute (ChemDraw puts them in the residue nickname instead), and no ChemDraw-authored biopolymer fixture has confirmed the Attachments dialog or Show Unlinked Branches yet. The parity table lists the rest.
- HELM paste gives contracted residue labels for peptides only (R13-3); RNA, DNA and CHEM polymers are drawn atom by atom (Contract Residues then gives a strand's residues).
- R13-4 open points: no ChemDraw-authored fixture yet shows how ChemDraw draws NH2/COOH termini, Linear Peptide, Show Bonds off or a line break, or which per-sequence settings it honours on a fragment. Linear Peptide and line breaks are kept in private attributes. Merge Side Chains With Residue only merges into a library monomer, and Contract is not on the residue menu (an expanded residue is no longer a residue).
- Copy As HELM reads a drawing that is one library monomer whole, so a linker with its own amide, thioether or ester is recognised (all 1233 installed monomers on the reference machine, stereoisomers included, R13-5 and R13-0), but a thioether drawn as a bridge between two residues is not cut. Repeat ranges, BLOB polymers and `?` positions are refused with a message.
- No ChemDraw-authored biopolymer file exists yet (fixtures 41, 41b and 42), so ChemDraw's own labels for D residues (`D-Ala`), the one-letter node text, the nucleotide residue labels of a strand (`dA`, `DNAC` …) and its terminal groups follow the installed Samples, strings in ChemDraw's program and chemistry, not a file ChemDraw wrote.

### Other features

- Plasmid maps are done (R7-6): the Plasmid map tool, the Plasmid bar and the map's context menu add, move, resize, restyle, recolour, name and delete regions and markers and set the base pairs. Region names are a Bondpaper attribute that ChemDraw does not show.
- Document Properties follow ChemDraw's model (R10-4): String, Whole Number and Decimal values, the rules Required, Recommended and Optional, a status column and sortable columns. Save waits for an empty Required property; an empty Recommended one is only marked, as ChemDraw does with its default settings. Since R11-3 they travel in ChemDraw's own CDXML and CDX form, taken from a file saved by ChemDraw (fixture 33), so ChemDraw's properties are read and written back exactly (byte-identical CDX subtree). ChemDraw lists the properties of a Bondpaper-written file correctly (window, 2026-12-17). Bondpaper's older `<property>` page elements are still read.
- ChemDraw style sheets (.cds) and template documents (.ctp) are read and, since R12-W, written: File ▸ Style Sheets ▸ Export as ChemDraw Style Sheet… and File ▸ ChemDraw Items ▸ Export Template Set as ChemDraw Templates. Bondpaper reads back what it wrote, and every installed .cds and .ctp survives read, write and read unchanged. That ChemDraw applies the exported sheets and shows the exported template grids as its own has not yet been checked in ChemDraw. Since R13-8 a style sheet without paper is written with the no-size page of ChemDraw's New Document sheet, and captions on a template page name its template.
- Spectra are done (R7-6, R13-8): JCAMP-DX and SPC import, peaks and atom assignment, integrals, overlays, Mass Spec Analysis, baseline correction (polynomial or through baseline points), smoothing, flattening, cropping and point edits of the trace, and 2D spectra from JCAMP-DX NTUPLES files drawn as contour plots. ChemDraw shows only the main trace of an overlaid spectrum, does not show Bondpaper's integrals, and shows a 2D spectrum as a picture (it has no 2D spectrum object). Not done: projections beside a 2D plot, 2D peak picking and cross-peak assignment, 2D formats other than JCAMP-DX.
