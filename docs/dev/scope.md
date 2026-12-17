# Scope

Bondpaper aims to give ChemDraw's drawing, chemistry and document features with its own interface. It reads and writes ChemDraw's CDXML and CDX files, including the documents that ship with ChemDraw. The items below are deliberately not replicated. Each one is either ChemDraw's interface rather than a feature, part of another product or service, operating-system integration, or an obsolete format. The tracker in [parity.md](parity.md) lists what is implemented and what is still owed.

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
- Writing ChemDraw .cds style sheets and .ctp templates (reading them is supported).

These formats are no longer in common use or are meant for 3D printing.

### 3D query

- 3D query constraints, Add 3D Property (pharmacophore points) and Augmented Clean Up.

These exist to build queries for 3D database searches. Bondpaper does not search databases.

## Deferred

### HELM and biomolecule tooling

- The HELM monomer toolbar and in-place sequence editing.
- The Biomolecule Editor, biopolymer clean-up and display settings, and monomer libraries.

This is ChemDraw Professional's biologics tooling and is a product of its own. Bondpaper has the Sequence dialog, HELM and FASTA copy and paste, and bead and full-atom sequences, but not this editor. Until it is done, Bondpaper's parity claim covers small-molecule ChemDraw.

### Partly covered

- Plasmid maps are done (R7-6): the Plasmid map tool, the Plasmid bar and the map's context menu add, move, resize, restyle, recolour, name and delete regions and markers and set the base pairs. Region names are a Bondpaper attribute that ChemDraw does not show.
- Document Properties follow ChemDraw's model (R10-4): String, Whole Number and Decimal values, the rules Required, Recommended and Optional, a status column and sortable columns, and Save waits for an empty Required property and asks about an empty Recommended one. Since R11-3 they travel in ChemDraw's own CDXML and CDX form, taken from a file saved by ChemDraw (fixture 33), so ChemDraw's properties are read and written back exactly (fixture 33, byte-identical CDX subtree); that ChemDraw lists a Bondpaper-written file's properties is not yet confirmed in ChemDraw's window; Bondpaper's older `<property>` page elements are still read.
- Spectra are done for 1D data (R7-6): JCAMP-DX and SPC import, peaks and atom assignment, integrals, overlays and Mass Spec Analysis. Still not done: 2D spectra, baseline correction and editing the trace itself; ChemDraw shows only the main trace of an overlaid spectrum and does not show Bondpaper's integrals.
