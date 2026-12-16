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
- DB HotLink and Chem3D HotLink.

These belong to other products or to online services. Bondpaper is a standalone editor and does not host scripts or plug-ins.

### Operating-system integration

- Quick Look and Explorer thumbnails.
- A real OLE server: double-click-to-edit of a drawing embedded in Word or PowerPoint.
- Drag-out scraps.

These are services of the platform, not drawing features. The substitute is the metafile round trip: a picture copied to Office carries the CDX, and copying or opening it again in Bondpaper restores the drawing. Double-click editing inside Office is the largest gap users will notice.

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

- BioDraw shapes and plasmid maps are read, drawn, transformed, recoloured and written back, and bio shapes can be drawn with the Bio shapes tools. Plasmid regions and markers cannot be added or edited one by one.
- Spectra are imported from JCAMP-DX, drawn, assigned to atoms and written back. There are no integrals, overlays or 2D spectra, and SPC import is not done.
