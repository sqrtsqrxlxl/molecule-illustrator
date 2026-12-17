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
- Monomer libraries (R12-H1): Bondpaper's own natural set of 32 hand-written monomers, then, read only at run time, the monomer files of an installed ChemDraw and a user file.
- Full HELM 2.0 copy and paste (R12-H1): Edit ▸ Paste Special ▸ HELM draws every atom of linear and cyclic peptides, disulfides, RNA and DNA with branches, CHEM linkers, caps and repeats. Edit ▸ Copy As ▸ HELM and HELM (Natural Analog) recognise library monomers by graph matching and write chains, branches and connections, including a disulfide between neighbouring cysteines (R12-0).
- Biopolymer editing residue by residue (R12-H2): the Monomer tool and Monomers window, typed sequences, insert, delete and replace, cyclisation, disulfide cross-links, Expand and Contract Residues, Biopolymer Clean Up and the residue display settings, written in ChemDraw's sequence form.

Still open:

- The Biomolecule Editor and the Monomer Manager.
- The limits of the editing: Contract Residues reads peptide chains whose links are rings and disulfides, a cross-link only joins two thiol residues, and DNA and RNA chains are written without `SequenceType`. The parity table lists the rest.
- HELM paste draws all atoms, not ChemDraw's contracted residue labels.
- Copy As HELM does not recognise thioether or ester linkers. Repeat ranges, BLOB polymers and `?` positions are refused with a message.

### Other features

- Plasmid maps are done (R7-6): the Plasmid map tool, the Plasmid bar and the map's context menu add, move, resize, restyle, recolour, name and delete regions and markers and set the base pairs. Region names are a Bondpaper attribute that ChemDraw does not show.
- Document Properties follow ChemDraw's model (R10-4): String, Whole Number and Decimal values, the rules Required, Recommended and Optional, a status column and sortable columns. Save waits for an empty Required property; an empty Recommended one is only marked, as ChemDraw does with its default settings. Since R11-3 they travel in ChemDraw's own CDXML and CDX form, taken from a file saved by ChemDraw (fixture 33), so ChemDraw's properties are read and written back exactly (byte-identical CDX subtree). ChemDraw lists the properties of a Bondpaper-written file correctly (window, 2026-12-17). Bondpaper's older `<property>` page elements are still read.
- ChemDraw style sheets (.cds) and template documents (.ctp) are read and, since R12-W, written: File ▸ Style Sheets ▸ Export as ChemDraw Style Sheet… and File ▸ ChemDraw Items ▸ Export Template Set as ChemDraw Templates. Bondpaper reads back what it wrote, and every installed .cds and .ctp survives read, write and read unchanged. That ChemDraw applies the exported sheets and shows the exported template grids as its own has not yet been checked in ChemDraw. A drawing-size page is written as A4 (a style sheet has no drawing to fit), and captions inside templates are not yet read.
- Spectra are done for 1D data (R7-6): JCAMP-DX and SPC import, peaks and atom assignment, integrals, overlays and Mass Spec Analysis. Still not done: 2D spectra, baseline correction and editing the trace itself; ChemDraw shows only the main trace of an overlaid spectrum and does not show Bondpaper's integrals.
