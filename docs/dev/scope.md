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

These are services of the platform, not drawing features. Embedding itself is covered: "Bondpaper Drawing" is an OLE local server registered per user on request (Insert ▸ Object, double-click to edit, Update, embedded-object copies), and the metafile round trip still works for pictures pasted before registration. What is left out is in-frame editing, where the container hosts the server's tools inside its own window. Dragging a selection into another program or another Bondpaper window is covered (R15-4); only the scrap files the reference program makes when a selection is dropped on the desktop are left out.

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
- Monomer libraries (R12-H1, R13-3): Bondpaper's own natural set of 55 hand-written monomers (the 20 amino acids, their 19 D forms, Aib, Nle, caps, sugars including 2'-O-methylribose, phosphate and phosphorothioate, bases and two linkers) and six generic BLOBs (R14-5), then, read only at run time, the monomer files of an installed ChemDraw, the user's libraries and added files, and the document library, in the order and with the switches of Preferences ▸ Monomer Libraries (R14-4; out of the box: built-in, ChemDraw's files, `monomers.json`, document). On the reference machine every installed monomer loads and builds: 1233 of 1233 recognised back by Copy As HELM, 0 not buildable, 0 skipped (19 deprecated or ambiguous entries are not loaded, as in ChemDraw's own lists; since R14-5 the 3 installed BLOB entries load too, as BLOBs without a structure, so 1236 load).
- Full HELM 2.0 copy and paste (R12-H1, R13-3, R13-5): Edit ▸ Paste Special ▸ HELM pastes a peptide whose monomers can all be residues as a contracted residue chain (termini, ring closure, R3–R3 cross-links), as ChemDraw does, DNA and RNA strands as contracted strands (R14-3; ChemDraw's Paste Special ▸ HELM also draws strands as residues, window 2026-12-18, though in its own monomer-graphics form), and draws every atom of CHEM linkers, inline-SMILES monomers and otherwise linked HELM (since R15-3 strands with modified nucleotides, any library sugar × base × phosphate, paste as contracted strands too). Edit ▸ Copy As ▸ HELM and HELM (Natural Analog) recognise library monomers by graph matching and write chains, branches and connections, including a disulfide between neighbouring cysteines (R12-0), from full structures and from contracted peptide chains and DNA/RNA strands alike.
- Biopolymer editing residue by residue (R12-H2, R13-5): the Monomer tool and Monomers window, typed sequences, insert, delete and replace, cyclisation, bridges between any two free attachment points through the Attachments window (disulfide, lactam, ester, thioester, side chain to tail), Expand and Contract Residues for peptides and for DNA and RNA strands, Biopolymer Clean Up and the residue display settings (Show Unlinked Branches included), written in ChemDraw's sequence form (`SequenceType` `Peptide3`/`Peptide1` for peptides with `AminoAcidTermini`, `DNA` or `RNA` for strands without it, R13-2). A typed or edited strand carries its phosphates: `dA` then `DNAC`, `DNAG` … (R13-0). R13-3: any library peptide monomer as a residue (D forms, Aib, Nle, the installed Signals and Pistoia monomers), HELM paste as residues, Switch Amino Acid Stereo, One-Letter Amino Acid Codes and Replace Current Monomer. R13-4: the residue right-click menu (Biopolymer ▸), Biopolymer Display in Document Settings and Object Settings (per-sequence settings), Show Bonds, Linear Peptide, Select Biopolymer Backbone, Merge Side Chains With Residue and Alt+Enter line breaks.
- The Biomolecule Editor (R13-7): HELM, sequence text and residue list of the selected biopolymer, edited in any of them and applied in one undo step.
- R14-0: an N-terminal acetyl cap (HELM `[ac]`) is drawn as an "Ac" terminus, so such a peptide pastes as residues and copies back as `[ac]`; hiding the terminal groups keeps a cap that is chemistry ("Ac", a C-terminal "NH2"). A residue whose label the reading machine does not know (a monomer library not installed there) is read from the structure stored in its nickname node, so the document keeps its formula and the residue stays in its chain; a `.bond` file saved from it carries that structure.
- Monomer Libraries and the Monomer Manager (R14-4): Preferences ▸ Monomer Libraries lists the built-in set, the installed ChemDraw files, added files, user libraries and the document library in search order, each switchable; the Monomer Manager browses and filters every monomer (also by substructure), makes a monomer from a drawn structure with R1…Rn, saves new versions, deprecates and activates, writing Pistoia-shaped JSON user libraries; a document carries the definitions of the user-library, added-file and document monomers its residues use and registers them when opened (a private form, since ChemDraw's own is not known yet).

Still open:

- Document monomers are kept on their residue node in ChemDraw 23's monomer form since R15-2 (fixture 41b_user_monomer), BLOBs likewise (fixture 43); carried nucleotide and CHEM monomers stay in Bondpaper's private `BondpaperMonomers` root attribute until a fixture shows their ChemDraw form, and whether ChemDraw opens a chain mixing its monomer nodes with Bondpaper's nickname residues is unchecked (parity R15-2 row). Whether ChemDraw's Monomer Libraries window loads a user library Bondpaper wrote is unchecked. BLOB monomers, RNA/DNA defaults and the L/D and α/β filters are done (R14-5); fixture 43 shows ChemDraw drawing a pasted unknown BLOB as a separate box without its link (its Copy As HELM drops the connection).
- X5 (R14-2): the attachment points a bridge joins, Linear Peptide and Alt+Enter line breaks are no longer private attributes. Bridges are written as ChemDraw's samples write them (connection points inside each residue node on the atom each bond leaves from, and the node's `BondOrdering`), and a second link between bonded residues as a second bond; Linear Peptide and line breaks are kept as the layout, which is where the evidence says ChemDraw keeps them (no attribute name in its CDXML table), and read back from Bondpaper's own rows. Unconfirmed in ChemDraw's window until fixture 41: ChemDraw's form for a lactam made in its own Attachments dialog, Linear Peptide and line breaks, and whether it accepts two bonds between one pair of residue nodes. Old files' private names are still read.
- No ChemDraw-authored biopolymer fixture has confirmed the Attachments dialog or Show Unlinked Branches yet. The parity table lists the rest.
- HELM paste gives contracted residue labels for peptides and, since R14-3, DNA/RNA strands (one switch, `helm_extra::STRANDS_AS_RESIDUES`; ChemDraw 23's Paste Special ▸ HELM does the same, window 2026-12-18 and fixtures 41a, 41b and 44); CHEM polymers and inline SMILES are drawn atom by atom. Since R15-3 a nucleotide of any library sugar, base and phosphate is one residue (`crate::nucleotide_parts`): the nickname table's label where it has the nucleotide, else Bondpaper's own `LR(A)` / `sP-LR(C)` spelling, a spelling of Bondpaper's own (ChemDraw 23 stores such a strand as separate monomer nodes, fixture 44, which Bondpaper reads into these residues; Bondpaper's paste of its HELM copies back as ChemDraw's text, round 15); the Monomers window's nucleotide defaults are no longer limited to R/dR/mR × P/sP (only parts whose strand-end caps differ from a drawn end's are greyed). A cyclic dipeptide or a bridge between residues that are already bonded is written as a second bond between the two residue nodes since R14-2 (older files' private `BondpaperAlsoPoints` is still read); CDXML, CDX and .bond all keep it.
- R13-4 open points: no ChemDraw-authored fixture yet shows how ChemDraw draws NH2/COOH termini, Linear Peptide, Show Bonds off or a line break, or which per-sequence settings it honours on a fragment (Linear Peptide and line breaks are kept as layout since R14-2, above). Since R14-3 Contract Residues is on the context menu of an expanded biopolymer, and since round 14 (wave 2) Merge Side Chains With Residue makes a new document monomer (`Lys1` …) when no library monomer is the merged structure; what ChemDraw's Merge Sidechains does in that case is unchecked.
- Copy As HELM reads a drawing that is one library monomer whole, so a linker with its own amide, thioether or ester is recognised (all 1233 installed monomers on the reference machine, stereoisomers included, R13-5 and R13-0), and since R14-3 a thioether bridge between two cysteines is cut out as an inline-SMILES CHEM linker and a cyclic dipeptide drawn as atoms is read. Repeats are written out and only repeat ranges (`'2-4'`) are refused, with a message that names the range and asks for one count (R15-3; expanding to the minimum was rejected because it draws another molecule; ChemDraw's own answer is unconfirmed); BLOB polymers paste as labelled boxes (R14-5), and a BLOB at a chain end follows inserts, Show Terminal Groups and Clean Up (round 14, wave 2); a `?` position is an unknown residue with no structure, left out of the formula (R14-3).
- When an opened or pasted document carries a monomer whose symbol a library in use has for another structure (structures compared by InChI with the caps told apart, stereo included), the document's monomer gets a free symbol (`K` → `Lys2`) with a status note, so the molecule never changes (R15-5). What ChemDraw does in that case (which definition wins, any message) is unchecked (§5 A9 of the round-15 checklist); this rule is the safe one until then.
- ChemDraw-authored HELM documents exist since 2026-12-18 (fixtures 41a–41h, 41b_user_monomer, 42, 43 and 44, all made with ChemDraw's Paste Special ▸ HELM). They are in ChemDraw's HELM monomer-graphics form, which Bondpaper reads as chains since R15-2 and writes back verbatim while a chain is unchanged; BLOBs and carried peptide monomers are written in that form, the rest of a chain in the text-label form below. Bondpaper writes the older text-label sequence form of the installed Samples, and the window check showed that ChemDraw reads that form, its own Cyclic Peptide sample included, as chains of anonymous CHEM or inline-SMILES monomers, not library monomers (X6). ChemDraw's own labels for D residues (`D-Ala`), the one-letter node text and the nucleotide residue labels of a strand (`dA`, `DNAC` …) in the text-label form still follow the installed Samples and strings in ChemDraw's program.

### Other features

- Plasmid maps are done (R7-6): the Plasmid map tool, the Plasmid bar and the map's context menu add, move, resize, restyle, recolour, name and delete regions and markers and set the base pairs. Region names are a Bondpaper attribute that ChemDraw does not show.
- Document Properties follow ChemDraw's model (R10-4): String, Whole Number and Decimal values, the rules Required, Recommended and Optional, a status column and sortable columns. Save waits for an empty Required property; an empty Recommended one is only marked, as ChemDraw does with its default settings. Since R11-3 they travel in ChemDraw's own CDXML and CDX form, taken from a file saved by ChemDraw (fixture 33), so ChemDraw's properties are read and written back exactly (byte-identical CDX subtree). ChemDraw lists the properties of a Bondpaper-written file correctly (window, 2026-12-17). Bondpaper's older `<property>` page elements are still read.
- ChemDraw style sheets (.cds) and template documents (.ctp) are read and, since R12-W, written: File ▸ Style Sheets ▸ Export as ChemDraw Style Sheet… and File ▸ ChemDraw Items ▸ Export Template Set as ChemDraw Templates. Bondpaper reads back what it wrote, and every installed .cds and .ctp survives read, write and read unchanged. That ChemDraw applies the exported sheets and shows the exported template grids as its own has not yet been checked in ChemDraw. Since R13-8 a style sheet without paper is written with the no-size page of ChemDraw's New Document sheet, and captions on a template page name its template.
- Spectra are done (R7-6, R13-8): JCAMP-DX and SPC import, peaks and atom assignment, integrals, overlays, Mass Spec Analysis, baseline correction (polynomial or through baseline points), smoothing, flattening, cropping and point edits of the trace, and 2D spectra from JCAMP-DX NTUPLES files drawn as contour plots. ChemDraw shows only the main trace of an overlaid spectrum, does not show Bondpaper's integrals, and shows a 2D spectrum as a picture (it has no 2D spectrum object). 2D formats other than JCAMP-DX are not read.

### Beyond ChemDraw (optional)

These go past what ChemDraw itself offers, so they are not owed for parity and are done only if wanted:

- Spectrum integrals as Bondpaper draws them (ChemDraw does not show them, above).
- Projections beside a 2D spectrum plot, 2D peak picking and cross-peak assignment (ChemDraw has no 2D spectrum object to do them on).
