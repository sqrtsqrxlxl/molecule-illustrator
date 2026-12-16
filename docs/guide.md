# Bondpaper user guide

Bondpaper is an independent Rust chemical drawing editor. This guide covers every tool and command; Help ▸ Contents (F1) opens it in the app. See [feature coverage and known gaps](dev/parity.md).

## Build and launch

Install Rust through rustup and the MSVC C++ build tools. The project pins its Rust toolchain. The release script remaps local paths in generated code, builds the executable and runs the tests.

```powershell
.\build.ps1
.\target\release\bondpaper.exe
```

The standalone executable accepts one or more file paths. For an example, open [aspirin.smi](../examples/aspirin.smi).

## Using the editor

- Click or drag to draw bonds. Dragging snaps to 15° steps at the drawing's bond length; Ctrl+E toggles Fixed Angles and Ctrl+L Fixed Lengths (also under Object; File ▸ Document Style sets the bond length and has both switches). Hold Alt for free length and angle. Clicking an atom sprouts the next bond in a 120° zig-zag; a fourth click on a chain carbon spreads the two new bonds 90° apart. Click near the outside of a bond with a ring tool to fuse a ring.
- Bond tools on an existing bond: the single tool turns a single bond into a double bond, then each click moves the second line right, left or to the center. Drag end to end over a bond to raise it from single to double, triple, quadruple and back. Dashed or bold on a double bond gives a dashed double (click again for aromatic) or bold double. Wedge, hash wedge, hollow wedge and dative tools reverse their own bonds. Wavy on a wavy bond gives a double bond, then an either double bond. The eraser lowers a bond's order one step at a time and removes an atom's label before the atom.
- Ring tools (Rings palette: 3–8 rings, benzene, cyclopentadiene, chair cyclohexane 1 and 2): click to place, drag to orient (the ring turns to follow the drag, 15° steps unless Alt). On a bond the ring fuses on the pointer's side; on an atom it is spiro-fused, or Alt+click sprouts it through a new bond (File ▸ Preferences swaps the two). Ctrl+click or Ctrl+drag (not chairs) draws a delocalized ring with an inner circle; Shift starts benzene or cyclopentadiene with a single bond. Structure ▸ Toggle Aromatic Display (Alt+K) switches the selected rings (or all) between Kekulé and circle. Over a bond, V fuses a 3-ring, Z a cyclopentadiene and 9 / 0 a chair.
- Chain tools: drag the acyclic chain tool for a zig-zag (the number of atoms shows at the pointer; drag back over the start to flip the zig-zag, hold Ctrl to keep the length while turning it). Click to type a carbon count, Alt+click to repeat the last count; from an atom the chain continues the zig-zag. The snaking chain tool places an atom each bond length along the pointer path. The chain angle (default 120°) is set in File ▸ Document Style.
- Ring double bonds sit inside their ring; terminal C=O and =CH2 are centered. Where bonds cross, the later or front bond stays continuous and the other is broken.
- Tap Space for the marquee selection tool (hold Space and drag to pan; this is a Bondpaper addition). Hold Alt while the marquee or lasso is active to swap them. Ctrl+Alt+Tab switches between the selection tool and the last drawing tool. Esc deselects everything and keeps the current tool. Click an atom, bond, caption, arrow or shape to select it (a bond on its own: Delete removes just the bond), Shift-click to add or remove, double-click for the whole structure or group, and drag a box around objects (atoms by position, other objects by their center), or drag a selection to move it. Tab and Shift+Tab select the next and previous structure. Right-click an object for its context menu (it never erases; choose Clear or press Delete). Scroll to zoom. F5 shows actual size, F6 (or Home) the whole drawing, F7 and F8 magnify and reduce.
- Hotkeys act on the hotspot: the atom or bond under the pointer, shown as a light-blue disc with a green dot or a light-blue band. Keys are case sensitive, and a key with no entry for that object does nothing (it never switches tools). Help ▸ Keyboard Shortcuts lists the active tables.
  - Over an atom, letters set labels: c h n o s p f i, l or C for Cl, b Br, B boron, L Li, S Si, d D, r R, x X, ! ?, and nicknames m Me, e Et, A Ac, P Ph, F CF3, N NO2, O OMe, E CO2Me, M MgBr, Z N3, H Cbz, Q Fmoc, y Boc. With atoms selected and the hotspot on one of them, the label goes on all of them in one undo step. Digits and some letters sprout groups and move the hotspot to the new end, so 1 1 1 grows a chain: 1 bond, 0 bond turning the other way (longer on a branched atom), 2 C=O on a CH2 or acetyl elsewhere, 3 or a phenyl, 4/5 wedged or hashed methyl, 6/7 cyclohexyl or cyclopentyl (spiro on a ring CH2), 8 =CH2, 9 two methyls, z ethynyl, v cyclopropyl, u cyclobutyl, K tert-butyl, k SO2, j/J a Cp or benzene η-ring (on a lone metal: below, then above, each bonded to the metal through a multicenter node; on a singly bonded atom the atom becomes the multicenter node of a ring and the hotspot moves to it), > a bond with a label box. + and − change the charge, . flags the atom as a numbered attachment point, ' shows the atom number, g selects the atom. Backspace or Delete removes the label, then the atom.
  - Over a bond: 1–3 order, d dashed, D dashed double, b bold, B bold double, w wedge, h or W hash wedge (press again to reverse), H hashed, y wavy, l r c double-bond side, f bring to front, v and 4–8 fuse a ring, 9 and 0 fuse a chair, a benzene, z cyclopentadiene, g select, Backspace or Delete remove.
  - Over empty canvas: x bond, X chain, t text, T brackets, e arrow, E chemical symbols, j benzene, J cyclopentadiene, g TLC plate tool, G orbitals. = opens Choose Nickname and / or ? Properties anywhere.
  - Without a selection the arrow keys walk the hotspot atom → bond → atom, Shift+arrows jump about three bonds, and Shift+Alt+arrows jump to the nearest other structure; with a selection they nudge it. Enter edits the hotspot atom's label; with a whole molecule selected it puts the hotspot on its heteroatom (or the atom farthest from a reaction arrowhead). The hotspot stays put when the pointer leaves the canvas.
  - To change the keys, save a hotkey file in the reference program's XML format (`Objects/Object type="Atom|Bond|Generic"/Hotkeys/Hotkey key command value`) as `%APPDATA%\Bondpaper\hotkeys.xml` and restart. Each object type in the file replaces that table; the last entry for a key wins. Function keys, Enter, Backspace and arrows cannot be assigned. Unknown commands are skipped and a malformed file is ignored, with a status-bar message.
- The tool palette has twenty-two buttons. A button with a small corner triangle holds a family of tools (multiple bonds, wedges, rings, arrows, brackets, symbols, orbitals, drawing elements): press and hold it, or click the triangle, to open its flyout, and pick a variant. The button then shows that variant, also after a restart. The ⇱ button in a flyout tears it off into a floating palette. Alt+click the selection button to swap Marquee and Lasso; the swap stays until the next Alt+click. The last buttons open the template library, the fragmentation tools (Mass Fragmentation, Synthesis, Retrosynthesis), the query tools, and the chromatography tools (TLC plate, gel plate, reaction map, table).
- View ▸ Toolbars shows the General, Style, Object and Structure toolbars (right-click a toolbar to show or hide the others); each button runs the menu command of the same name and greys out when the command does not apply. The zoom box at the right of the menu bar offers 12–800 % and Other… (1–999 %). Magnify (F7) and Reduce (F8) keep the selection, or else the last drawn object, in view.
- File has Recent Files (the last ten drawings opened or saved), Open Samples (the bundled `examples` folder), Revert (reload the last saved version, after a confirmation) and List Nicknames…; Edit ▸ Insert File… adds another drawing beside the current one. Structure starts with Atom Properties…, Bond Properties…, Expand Label, Contract Label… and Define Nickname…, and has the Query panel and NMR Prediction. Help ▸ Contents (F1) opens this guide in the browser; Help ▸ Keyboard Shortcuts shows the shortcut tables, also once on first launch.
- Right-click menus: the canvas (paste, select, Clear, Convert Name to Structure, Insert File), atoms (label, Insert Generic Label A/M/Q/X/R, properties, charge, radical, and Molecule ▸ Select, Check, Clean Up and Copy As for the whole molecule), bonds (styles, Query ▸ Any, S/D, S/A, D/A, Topology ▸, position, front/back, Bond Properties…), a selection of several objects (Align, Distribute, Add Frame, Join, Group, front/back, flip, rotate, scale, Center on Page, colours), chemical symbols (front/back, delete), shapes and brackets (style, Shadowed, bracket shape, flip, rotate, scale, Center on Page) TLC plates (Add, Duplicate and Delete Lane, Add Spot, Show Rf, origin, front, borders, side ticks, transparency, spot styles and colours, Set Rf) and gel plates (scale, units, range, bands, lanes).
- The menu bar follows the familiar File, Edit, View, Object, Structure, Text, Curves, Colors, Window and Help layout. Each item shows its shortcut, items that do not apply to the selection are greyed out, and Alt plus the underlined letter opens a menu. Edit ▸ Undo names the action it will undo, and Ctrl+Y repeats the last object or text command.
- Copy (Ctrl+C) puts the selection, or the whole drawing, on the system clipboard as CDXML text, binary CDX ("ChemDraw Interchange Format" on Windows), an MDL molfile ("MDLCT"), an enhanced metafile (vector picture for Word and PowerPoint) and a bitmap, so pasting into a text editor gives CDXML. Paste (Ctrl+V) prefers binary CDX and reads CDXML, MOL/SDF/RXN (V2000 or V3000), CML or a SMILES string or name from the clipboard; other text becomes a caption, and an empty clipboard falls back to the last Bondpaper copy. Pasted and inserted structures are scaled so their median bond length matches the document's bond length. Pasting CDX or CDXML into an empty document whose settings differ asks **Adopt settings** (take the source bond length, line widths and font sizes; one undo step) or **Scale to document**. Edit ▸ Copy As writes CDXML (Ctrl+D), SMILES (Ctrl+Alt+C; aromatic bonds as lowercase atoms, reactions as reaction SMILES), Molfile V3000 (Ctrl+Alt+O; reactions as RXN V3000) or V2000 (Ctrl+Shift+Alt+O) or HELM (Ctrl+Alt+E; peptide, DNA and RNA chains of standard residues give e.g. `PEPTIDE1{A.C.G}$$$$V2.0`, anything else shows "Not a biopolymer"). Copy As SMILES on a reaction says it copied reaction SMILES (SMIRKS). Copy As InChI and InChIKey write the standard InChI (for example `InChI=1S/C9H8O4/...` for aspirin) and its key, including tetrahedral and double-bond stereo layers; a reaction, query or isotope-labelled structure gives a status message instead. Edit ▸ Paste Special reads SMILES or a name (Ctrl+Alt+P), a standard InChI (InChI), Molfile, RXN, CML or CDXML text (Ctrl+Shift+Alt+P) simple linear HELM (Ctrl+Shift+E), FASTA Peptide, DNA or RNA (`>name` header lines, one structure per record) and biopolymer text such as `H-Ala-Gly-NH2` (C-terminal amide) or `H-Ala-Gly-OH`.
- Object has Fixed Lengths (Ctrl+L) and Fixed Angles (Ctrl+E), Join (Ctrl+J), Bring to Front/Send to Back (F2/F3), Rotate 180° horizontal or vertical (Ctrl+Shift+H/V, wedges swap so stereo is kept), Flip, Rotate… (Ctrl+R), Scale… (Ctrl+K), Align and Distribute (Ctrl+Shift+Alt+L/C/R/T/M/B, H/V) and Center on Page. Structure has Clean Up Structure (Ctrl+Shift+K) and name conversion both ways (Ctrl+Shift+N, Ctrl+Alt+N).
- Clean Up Structure (Ctrl+Shift+K) redraws the selected molecules, or all of them, with the document bond length: rings become regular polygons, chains zig-zag at 120°, triple bonds stay straight and bonds settle on a 15° grid. Wedges, R/S and E/Z are kept, and running it again changes nothing. Bridged and cage ring systems that cannot be drawn as fused polygons get a fixed depiction when Bondpaper knows the skeleton: bicyclo[2.2.1] (norbornane, camphor), bicyclo[2.2.2], bicyclo[3.3.1], bicyclo[3.2.1] (tropane), bicyclo[3.1.1] (pinane), adamantane and cubane. The depiction is turned (or mirrored) to match how the structure was drawn. Other bridged systems are evened out with springs instead. A partly selected molecule only moves its selected atoms. Clean Up Reaction (Ctrl+Shift+X) lines reactants, "+" signs, arrows and products up on one baseline with equal gaps, centers the condition text over and under each arrow, lengthens the arrow to fit it and wraps long schemes onto a new row. Several conditions over or under an arrow are stacked one per line, centered, with equal spacing; a molecule drawn over the arrow (a reagent) is shrunk to at most 0.8 and stacked with them, and the arrow is made at least as long as the widest line plus half a bond length at each end.
- Problems are boxed in red on the canvas: valence or charge errors, unrecognized labels, isolated bonds, overlapping atoms, atoms lying on other bonds, wedges that do not define a stereocenter, hydrogen bonds that do not run from an H to an acceptor (N, O, F, S, Cl, Br, I or a negative atom), bent sp atoms (a triple bond or two double bonds with an angle under 170°), unbalanced parentheses in interpreted atom labels or chemically interpreted captions, and isotopes with no known mass (for example 99C). The boxes never print or export. Turn them off with View ▸ Show Chemical Warnings or per category in Preferences ▸ Warnings. Right-click an atom or bond for Explain This Warning and Display Warnings. Structure ▸ Check Structure steps through the problems in the selection or drawing (Ignore, Ignore All, Stop); Preferences can run it on every copy. Structure ▸ Toggle Hydrogen Display hides explicit H on carbon, keeping charged, isotopic, heteroatom and stereocenter H, and shows them again when none are left to hide. Text styles apply to selected captions (Ctrl+T/B/I/U/F, F9/F10, Ctrl+Shift+L/C/R).
- File ▸ Preferences sets hover tolerance, the start tool, label options, warning switches, undo levels and the autosave interval. Unsaved drawings are autosaved to %LOCALAPPDATA%\Bondpaper\recovery and reopen after a crash; a normal exit removes them. View ▸ Info Window shows pointer, drag, selection and bond geometry in points; Ctrl+H shows a crosshair.
- Save as .bond to keep editable objects. Import or export subsets of .cdx, .cdxml, .cml, .mol (V2000; V3000 is read), .rxn (V2000; V3000 is read) and .smi (one molecule or reaction string). All eighteen bond kinds, double-bond positions and front/back stacking survive CDX and CDXML; MOL keeps wedge, hash, wavy, aromatic, dative (type 9), hydrogen (type 10) and either-double bonds and writes the others as their nearest order, which the status bar reports. CDXML writes labels as nickname or fragment nodes with their inner structure, and MOL as superatom (SUP) S-groups, so labels come back as labels. Shapes, brackets, orbitals and polygons, captions, arrows (with their atom and bond links), chemical symbols, ring circles, groups, TLC plates and the document settings (bond length, line widths, hash and double-bond spacing, chain angle, label and caption sizes) are written to CDXML and CDX and read back. Export .svg for vector illustrations. Keep original files, especially those with stereo, annotations or advanced data.

## Test

```powershell
cargo test --release --locked
cargo clippy --release --all-targets --locked -- -D warnings
```

The build and tests use independently authored code, generated structures and original examples. No proprietary installation or native assets are required.

## Analysis and collections

Analyze lists disconnected molecules. Choose one to see inferred formula, approximate molar mass, formal charge and mass percentages. Enable temporary atom indices to match warnings to the drawing. The bottom strip summarizes everything on the canvas.

SDF import lays out up to 256 V2000 records as 2D structures. Record metadata, names, 3D coordinates and original record boundaries are omitted. SDF export writes each connected component as a separate record, so a salt can split across records.

## Chemical properties

Choose **View › Chemical Properties** to open the Chemical Properties window. It reports, for the selected structure (every molecule touched by the selection) or the whole drawing: formula, molecular weight, exact mass, cLogP and molar refractivity (Wildman–Crippen atom contributions), topological polar surface area (Ertl fragments, N/O and with S/P), Lipinski H-bond donors (N–H + O–H) and acceptors (N + O), rule-of-5 violations, rotatable bonds, heavy atoms, rings, aromatic rings and fraction sp3.

It also estimates the normal boiling and melting points by the Joback group method and the aqueous solubility as LogS by the ESOL equation, which uses the cLogP, molecular weight, rotatable bonds and aromatic atom fraction of this window. A structure with a group the Joback method does not cover (metals, silicon, a parent such as methane, and imines for the melting point) reports which group is missing instead of a number. pKa, Henry's law constant and the critical constants are listed as not available.

**Copy table** puts a tab-separated table on the clipboard. **Report** pastes every row as one caption under the structure, where it can be moved, restyled or deleted like any other caption. Rings and aromaticity are perceived from the drawn Kekulé structure. Values are estimates; elements without Crippen parameters (for example B, Si, metals) contribute zero and are listed.

## NMR prediction

Tick **View › NMR Prediction** to open the estimated spectrum for the molecule containing the first selected atom, or the largest molecule when nothing is selected. The ¹H and ¹³C tabs show a stick spectrum, with ppm decreasing to the right, and a peak table. The ¹H table lists shift, integration, first-order multiplicity and atom numbers. The ¹³C table lists shift, count and carbon type. Hover or click a stick or a table row to select the atoms behind the signal. Copy peak list puts a journal-style line on the clipboard.

Shifts come from textbook additive increments: alkane alpha, beta and gamma terms, alkene gem, cis and trans terms, benzene ortho, meta and para terms, pyridine and five-membered heteroaromatic bases, fixed carbonyl families and typical OH, NH and COOH ranges. Topologically equivalent atoms merge into one signal. Multiplicity applies the n+1 rule to vicinal non-equivalent C–H neighbours and ignores exchangeable protons. Expect roughly ±0.3 ppm for ¹H and ±5 ppm for ¹³C on simple molecules, and larger errors for strained, crowded or highly functionalised structures. Coupling constants, long-range and diastereotopic effects, solvents and stereochemistry are not modelled. Alkene cis and trans terms follow the drawn geometry.

## Stereochemistry

Tick **Structure › Show Stereochemistry**, or **Show stereochemistry** in the Analyze panel, to label tetrahedral stereocentres with (R)/(S) and double bonds with (E)/(Z) on the canvas. Configuration is read from wedge and hash bonds whose narrow end sits on the stereocentre; double-bond geometry comes from the 2D drawing. Priorities follow the CIP sequence rules 1 (atomic number, with duplicate atoms for multiple bonds and ring closures) and 2 (mass number). The Analyze panel lists every stereocentre, including undefined ones drawn without a wedge; hover an entry to see the priority order, click it to select the atoms. The labels are an on-screen overlay and are not written to exports. A centre whose only tie is between two branches that differ in configuration gets a lowercase pseudo-asymmetric descriptor (r)/(s) (rules 3 and 5; Z before E, R before S). To show descriptors on part of a drawing only, select atoms or bonds and choose **Show Stereochemistry** in the Query menu; selected indicators become part of the drawing and its exports, and the eraser hides a single indicator. Rule 4 (like/unlike pairs), allenes, atropisomers and double bonds in rings smaller than eight are not assigned.

## Systematic names

Analyze shows a name for the selected molecule: a common name from the built-in dictionary when one matches, otherwise a generated IUPAC-style name, for example 3-ethyl-2-methylhexane, 4-methylcyclohexane-1-carboxylic acid or ethyl 4-aminobenzoate. Insert from SMILES or name (Edit menu) also accepts these names, including locants, multipliers, parenthesized substituents and ester names such as isopropyl 2-bromopropanoate.

Names cover these parents and groups:

- Fused and retained ring parents with fixed numbering: naphthalene, anthracene, phenanthrene, indene, azulene and fluorene, with hydro prefixes and indicated hydrogen (2,3-dihydro-1H-indene, 1,2,3,4-tetrahydronaphthalene, decahydronaphthalene).
- Heterocycles: pyridine, pyrimidine, pyrazine, pyridazine, furan, thiophene, 1H-pyrrole, 1H-imidazole, pyrazole, 1,3-oxazole, 1,3-thiazole, triazoles, tetrazole, pyran, 1H-indole, 1-benzofuran, 1-benzothiophene, 1H-benzimidazole, 1,3-benzoxazole, 1,3-benzothiazole, indazole, quinoline, isoquinoline, quinoxaline, quinazoline, 9H-purine, 9H-carbazole, acridine, and the saturated rings piperidine, piperazine, morpholine, pyrrolidine, oxirane, oxetane, 1,4-dioxane and others.
- Bridged and spiro systems by von Baeyer and spiro rules, with replacement prefixes: bicyclo[2.2.1]heptane, tricyclo[3.3.1.1^{3,7}]decane (superscripts are written as ^{3,7}), spiro[4.5]decane, 7-oxabicyclo[2.2.1]heptane.
- Sulfur, phosphorus, silicon and boron: sulfonic acids, sulfonamides (4-methylbenzenesulfonamide) and thiols as suffixes; sulfanyl, sulfonyl, sulfinyl, sulfo and sulfamoyl prefixes; phosphonic and boronic acids and phosphonate esters (diethyl benzylphosphonate); silane, phosphane and borane parents (tetramethylsilane, triphenylphosphane).
- Stereodescriptors from the drawing: (R)-butan-2-ol, (E)-but-2-ene, (2R,3R)-butane-2,3-diol. A single descriptor is written without a locant. A drawn double bond always has a geometry, so it is named E or Z. Stereocentres in one "and" enhanced stereo group, or a structure with a Racemic flag, give rac-; one "or" group or a Relative flag gives rel-; the first centre is then cited as R.

When a structure cannot be named, the Name analysis caption says why, for example "not supported: coordination compound" for ferrocene. Ring systems without a retained name that are not bridged or spiro (pyrene, steroids drawn aromatic), lactams, lactones, anhydrides, charged species and salts are not named.

Convert Name to Structure reads the same names, with stereodescriptors and rac-/rel-, and the common spellings ChemDraw uses (benzo[d]imidazole, benzo[b]thiophene, oxazole). Tick "Paste name below structure" to add the typed name as a caption under the new structure.

Structure ▸ Add Structure to Dictionary… stores the selected structure, or the whole drawing, under a name of your choice in %APPDATA%\Bondpaper\dictionary.json. Convert Name to Structure and Paste Special ▸ SMILES look names up there before the built-in names and the systematic parser, and the Name caption shows the dictionary name for a matching structure when no systematic name exists.

Naming covers one acyclic or monocyclic molecule built from C, H, N, O and halogens. The principal group is chosen from carboxylic acid, ester, amide, nitrile, aldehyde, ketone, alcohol and amine. Rings take precedence over chains, followed by chain length and unsaturation, and numbering gives lowest locants. Substituents are numbered from the attachment point, for example (2-chloroethyl), and isopropyl, isobutyl, sec-butyl, tert-butyl and benzyl keep their retained names. Fused or heterocyclic rings, stereodescriptors, charged species other than nitro, anhydrides and acyl halides return no name. Check generated names before publication.

## Biopolymer sequences

Structure › Insert Sequence… opens a dialog for peptides (one-letter codes such as `GAS`, or three-letter codes such as `Gly-Ala-Ser`, `H-Ala-Gly-OH` or `AlaGlySer`), DNA (`ACGT`) and RNA (`ACGU`). Unknown letters are reported with their position. The dialog shows the neutral formula, average mass and monoisotopic mass, and can copy the SMILES or a simple HELM string such as `PEPTIDE1{A.G.S}$$$$`.

Insert structure draws every atom. Peptides run N to C along a zig-zag backbone with free H2N/COOH termini. Strands run 5′ to 3′ from top to bottom with free hydroxyl ends and neutral phosphodiesters. Stereocentres are not drawn. Full structures are limited to 600 atoms, roughly 70 residues or 20 nucleotides. Insert beads draws up to 1000 residues as coloured circles with letters, terminus labels and a mark every tenth residue. Beads are ordinary shapes and captions, so you can edit or restyle them.

Edit ▸ Copy As ▸ HELM (Natural Analog) works like Copy As HELM but also accepts modified chains. A residue that differs from a standard one only by charge, isotopes, hydrogens or bond orders (for example a protonated lysine) is written as that residue. A residue that matches nothing is written as `X` in a peptide and `N` in a DNA or RNA strand, so an N-methylated glycine between two alanines gives `PEPTIDE1{A.X.A}$$$$V2.0`. A structure with no recognisable residue still shows "Not a biopolymer".

## Atom numbering

Choose **Numbers** and click atoms in order. Shift-click clears a number. Use **Number selected** or **Number all** for a sequence in document order. Set a starting value, prefix, suffix, decimal, letter or Roman style (decimal above 3999). You can reverse a batch, skip explicit hydrogens or restart per molecule. A sequence skips labels already in use outside the batch. Select one atom before opening Numbers to set a custom label such as `2a` or `3′`.

Use **Select** to drag a number independently. **Reposition** restores automatic placement. Numbers stay with atoms during edits and are independent of reaction mapping and the temporary analysis indices. Try [numbered.bond](../examples/numbered.bond).

Save as .bond to retain manual offsets. CDXML carries [AtomNumber](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_AtomNumber.htm) and [ShowAtomNumber](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_ShowAtomNumber.htm). Binary CDX carries the same properties, including non-ASCII labels. Chemical text exports omit these annotations.

## Templates

Choose Templates for built-in groups and ring systems. Hover over a named fragment for a preview. Enter a name and click **Add from drawing** to save selected atoms and bonds, or the whole structure if no atoms are selected. Captions, figures and arrows stay in the drawing.

**My templates** is shared across tabs and restarts. Rename or remove entries here. **Note** adds an annotation to a template; it appears in the template's tooltip together with its name, formula and a preview. Notes are saved in the library file and travel with Export and Import. On Windows the library lives in `%LOCALAPPDATA%\Bondpaper\templates.bondlib`. Use **Export** to back it up and **Import** to merge a library. An exact duplicate is skipped. If two different entries share a name, the merge stops without changing the library. Use **Reload** after editing in another window. Libraries support up to 1,000 templates and 16 MiB.

Click a template and place it on the canvas. Drag to choose orientation; Alt+drag resizes instead. Placing a fragment's star on an atom connects the fragment there. Clicking a bond with a template that has no star fuses it onto the bond (one template edge on the bond, the rest on the pointer's side, atoms that land on existing atoms merged and double bonds re-paired). The **Palettes** section groups generated templates into Aromatics, Cycloalkanes, Bicyclics (including camphor, pinane, tropane, adamantane and cubane in the Clean Up depictions), Functional Groups, Cp Rings & Metallocenes, Stereocenters, Conformers, Amino Acids, Hexoses (Haworth and Fischer projections), Polyhedra and Amino Acid Side Chains (each with a star to attach to an α-carbon). Hover over a palette template to see its name, a short description and its formula.

Colours in a template (atom and bond colours, highlights and ring fills) are kept when you place it, and each colour is added once to the document palette in the Colors menu. The palette keeps the 20 most recent custom colours. Drag a template from a palette onto the drawing, or click **Tear off** to keep a palette open in its own window. All default templates are generated from chemical notation or geometry.

The importer expands single-port nested fragments. The More menu includes an R label, an N/O element list and a carbon doublet marker. Use .bond or CDXML for query labels. Unresolved queries disable mass estimates.

## Reactions and images

Open [the example reaction](../examples/reaction.cdxml) and select Analyze. For a single arrow, the panel assigns each molecule by its center relative to the endpoints, checks atom and formal-charge conservation and solves for a unique positive integer ratio. The mmol control scales theoretical amounts. This checks the algebra only. It cannot determine chemical feasibility, yield or conditions.

File ▸ Export ▸ image formats writes PNG, BMP, TIFF, JPEG, GIF, EMF (vector, for Office) and EPS (vector). The image is cropped to the drawing with a 2 pt border. Set the resolution (72–1200 dpi, default 300) and PNG/GIF transparency in the same submenu: at 300 dpi the image is 300/72 pixels per printed point. Edit → Copy as image copies a white-background bitmap. The rasterizer uses system fonts. WMF (Windows metafile) is also offered, for older Office versions and publishing tools; its text uses the Western character set, so use EMF when labels contain Greek letters or other symbols.

Metafile pictures keep the structure. The EMF that Copy puts on the clipboard, and EMF and WMF files from Export, carry the drawing's CDX inside the picture as a private comment. Paste a structure into Word or PowerPoint, copy the picture there later and paste it back into Bondpaper: the editable drawing returns, not a picture. Saving the picture from Office as an .emf or .wmf file and opening it (File ▸ Open or Edit ▸ Insert File) works the same way. A metafile from another program that has no structure inside arrives as the note "Picture has no structure". Bondpaper also reads raw CDX or CDXML that other programs put in metafile comments.

## Documents

Open several files together or drop files onto the editor. Ctrl+N creates a tab. Ctrl+Tab or the Window menu switches tabs and Ctrl+W closes the current drawing. Each document has separate undo history. The internal clipboard is shared across tabs.

## Drawing style and print layout

Style controls line width, multiple-bond spacing, ink, atom and caption sizes, visible carbons, and the image export resolution. These options are saved in .bond. File ▸ Page Setup (Ctrl+Shift+P) chooses the paper (Letter, Legal, Tabloid, A3, A4, A5, B5, a custom width × height in inches, or the drawing bounds), orientation, margins (default 0.5 in), the scaling, the paper source, the number of pages across and down, and a header and footer. Scaling (10–400 %) sets the printed size relative to the document: at 50 % the drawing prints at half size, for printing and PDF export alike. Paper source lists the trays of the default printer (Automatic lets the printer choose). On Windows the paper size, orientation and tray go to the printer driver with every print job. Header and footer codes: &f file name, &p page number, &d date, &t time, &l, &c and &r for the left, centre and right sections, && for an ampersand. With more than one page the drawing is tiled over the pages (page breaks show in the page view) and Print (Ctrl+P) and Export PDF produce one PDF page per sheet. Larger drawings shrink to fit. Choose **Poster** in Page Setup to give neighbouring pages a shared overlap (default 0.25 in) with crop marks on the cut lines and registration targets, so the sheets can be trimmed and taped together. **Page definition** (Page Setup, or Document Style ▸ Page Definition) places the drawing on the page: Center, TL,4 (top left, at most 4 in wide), ID Term (indented 0.5 in, 3.25 in wide), Flush Left, Flush Right, Reaction-1-column (3.25 in) and Reaction-2-column (7 in); the Multi-Column definitions also arrange the separate structures, captions and arrows into rows 4 in wide (left-aligned or centred).

Print (Ctrl+P) opens a dialog: printer (the default first), all pages, a page range or the selection only, copies, scaling 25–400 % (100 % fits the drawing to the pages), Print background color and Print to file (PDF). On Windows the pages are sent directly to the chosen printer.

File ▸ Document Style ▸ Document Settings… edits the drawing lengths in cm, in or pt (fixed length, bond spacing, line, bold and margin width — the gap between a bond end and an atom label —, hash spacing, chain angle), the atom label face, size and style, the caption face, size and line spacing used for new captions, and the foreground and background colours. The background shows on the canvas and in exports; it prints only with Print background color.

Box-select atoms, captions and arrows together. Shift-click toggles individual objects. Drag a selection to move it, use arrow keys to nudge by one unit or Shift+arrows for ten. Drag the end of a single arrow to resize or redirect it.

A selection shows a frame. Drag the round knob above it to rotate (15° steps while Fixed Angles is on, free with Alt; the status bar shows the angle), a corner square to scale proportionally, a side square or Shift+corner to stretch along one axis, and hold Ctrl to scale about the center. Alt-drag the center "+" to move the center of rotation; it snaps to atoms. Double-click the knob for Rotate… or a square for Scale…, which can also scale so the median bond equals the fixed length or a length you type. Alt+Up/Down rotates the selection 15° counterclockwise/clockwise, Alt+Left/Right 1°. A substituent selected on its own (joined to the rest by one bond) rotates about the atom it hangs from. Ctrl+drag the knob, or tick "Rotate atom labels too" in Rotate…, to turn the atom labels with the structure. After a corner scale Bondpaper asks whether to scale the bond length, line widths and text sizes too; No scales positions only.

Shift+drag a selection to keep the move horizontal or vertical; Shift+drag an unselected atom (also with a bond tool) to move only that atom. Ctrl+drag or Alt+drag of a selection leaves the original in place and moves a copy (Ctrl+Shift+drag keeps the copy on an axis); groups and electron-pushing arrow links come along with the copy. An atom dropped onto another atom merges into it, so dragging one end of a chain onto the other closes a ring. Join (Ctrl+J) merges two selected atoms, fuses two selected bonds from different structures, merges overlapping selected atoms, or joins three or more separate atoms at the first one selected (the label of the front-most is kept). Over a bond, g selects just that bond. The hydrogen-bond tool draws only from an explicit H atom. With the chain tool, Ctrl+Alt+drag (Fixed Lengths off) grows the chain away from the pointer.

Object ▸ Group (Ctrl+G) and Group Integral bind objects; groups can be nested. Click selects a member of a plain group, double-click the whole group; integral groups always select as a unit. Ungroup (Ctrl+Shift+G) removes one level. Align lines objects up with the selected object highest on the page (a partly selected structure moves whole), and Distribute leaves equal gaps between three or more objects. Bring to Front and Send to Back also change which selected bond is drawn on top where bonds cross.

## Document presets, rulers and preferences

File ▸ Document Style applies a preset to the whole drawing: ACS Document 1996 (14.4 pt bonds, 0.6 pt lines, 2.0 pt bold, 18% spacing, 2.5 pt hashes, 10 pt labels), New Document, RSC style, Wiley style, or the Bondpaper default. The drawing is rescaled to a uniform mean bond length and the PDF prints at the preset's point sizes. Generated styles: New Slide (30 pt bonds, 4 pt bold, 1.6 pt lines, 12/16 pt text), Dark Mode (light ink on a dark background), J. Mol. Mod. 1 and 2 Column (14.4 pt, Times, page definition one or two columns), SYNTHESIS/SYNLETT (17 pt, A4) and Helv. Chim. Acta (17 pt, 2.9 pt bold, 0.54 pt lines), Nature Research, Adv. Synth. Catal., J. Het. Chem., Science of Synthesis, New A4 Document (the New Document values on A4 paper), Phytomedicine (20 pt bonds, 1.33 pt bold) and Show Terminal Carbon Labels (ACS sizes with carbon labels shown; choosing another preset turns them off again). The journal styles other than ACS, Phytomedicine and New A4 Document are approximations; check current author guidelines. The same menu chooses the preset for new documents.

Style sheets: in Document Style, type a name and Save to keep the current settings (style, label and caption faces, background, palette) in %APPDATA%\Bondpaper\styles\<name>.json. Saved sheets are listed in the same menu; click one to apply it (the drawing is rescaled to the sheet's bond length). Apply Settings from… applies a sheet file from anywhere and merges its palette colours.

Object ▸ Object Settings… (also on the atom, bond, caption and selection right-click menus) changes the selected objects only: fixed bond length, line and bold width, hash and bond spacing, margin width, atom label font, size and style, caption font, size and style, and colour. Changing the fixed length rescales the selected structures, and new bonds drawn from those atoms use it. After OK, Bondpaper asks whether new objects should use the settings too. Yes also makes them the document settings, and other objects keep their current look. No changes the selection only. Apply Object Settings from ▸ Current Document returns the selection to the document settings. A saved style sheet or Other… (a drawing or style sheet file) applies all of that source's settings to the selection. The values are saved in .bond and exported to CDXML as attributes on each atom and bond (LineWidth, BoldWidth, BondSpacing, HashSpacing, MarginWidth, BondLength).

File ▸ Preferences has six tabs:

- General: hover tolerance, start tool, label options, undo levels, autosave, and Show "Chiral" instead of "Absolute" on stereo flags. Stereo flag options control MDL files: show flags when a molfile has the chiral flag set, leave out the default absolute (STEABS) collection when writing V3000, and ignore the top-level chiral flag. With the last option on, Save As Molfile and Copy As Molfile write V3000 without the flag.
- Building/Display: IUPAC numbering in names (off gives 2-butanol rather than butan-2-ol), parentheses around stereo descriptors, hide alternative-group attachment ranks, always display and print atom-map numbers (when off they show only while the Atom Map tool is active), Automatic Reaction Mapping (when off, an Atom Map drag maps only the dragged pair), print background colour, and 35 mm slide guides (a 7 × 10.5 in frame in the page centre that never prints).
- Open/Save: the file type the Open dialog shows first, the format File ▸ Save uses for new documents (Bondpaper or CDXML), and Prompt for Comment. With Prompt for Comment on, Save asks for a comment first. The comment is stored in .bond and written to CDXML as the document Comment.
- Directories: the items folder for templates, nicknames and style sheets, the autorecovery folder and the default document folder. Each has Browse… and Default.
- Warnings: one switch per warning category.
- ChemNMR: the default spectrometer frequency and solvent shown in the NMR window and in copied peak lists, for example "1H NMR (400 MHz, DMSO-d6, predicted)". The shifts are still predicted the same way. Frequency and solvent are labels and do not change the prediction.

View shows rulers (F11) and, under Page and Units, rulers in cm, in or pt and the export page (any Page Setup paper, portrait or landscape, or drawing bounds) with its margin. The outline uses the same placement as PDF export. Grid, snap, colors, rulers, page view, units, default preset and the last file folder are saved to %LOCALAPPDATA%\Bondpaper\settings.json and restored at startup.

## Formatted captions

Choose **Text** or press **T**, then click the canvas. Click an existing caption with Text or double-click it with Select to edit. Enter inserts a new line. Use Ctrl+Enter or Apply to commit the changes together, or Esc to cancel.

Select characters to format them. With no selection the controls affect the whole caption. Use bold, italic, underline, size, color, subscript or superscript. Alignment applies to the entire caption. **Formula** lowers digits and raises plus and minus signs. It is a formatting shortcut for simple formulas. Select isotope numbers or charge magnitudes separately and choose Superscript where needed.

See [the caption example](../examples/captions.bond). Editable captions are stored in .bond and exported to SVG, PNG and PDF. CDXML exchange implements a subset of [text runs](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/DataType/CDXString.htm) and [justification](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Justification.htm). Caption typefaces chosen in Text ▸ Font are written to the CDXML font table and read back. Font availability can affect spacing and symbol coverage. The Windows editor uses installed Arial and Segoe UI Symbol when available.

## Text menu, linked analysis and character map

Text ▸ Font, Size, styles and alignment act on the selected captions and on the atom label being edited or selected. Justified is Ctrl+Shift+J and Automatic label alignment Ctrl+Shift+M; Stacked Above puts the other parts of a label above the bonded atom. Line Spacing… offers Automatic, Variable and Fixed. Interpret Chemically treats a caption as a formula, or switches an atom label to plain text that adds nothing to the formula and gives no warning.

In the caption editor, Tab applies the caption and starts the next cell 20 pt to the right; Tab in an empty cell starts a new row under the first cell. With the "Alt+Enter inserts a new line" preference on, Enter applies captions and Alt+Enter breaks lines; with it off, Enter breaks lines and Ctrl+Enter applies.

Analysis captions (label menu ▸ Analysis, or the Analysis window's "Analysis captions" button) add a Name, Chemical Formula, Exact Mass, Molecular Weight, m/z, Elemental Analysis or All caption under each molecule. They update after every edit unless Auto-update is unticked, move with the molecule and disappear with it. Structure to Name (Ctrl+Alt+N) makes a linked name caption. The Analysis window's Decimals sets the places shown and Paste drops the shown values in a caption under the selection or the drawing.

Document Settings ▸ Property Labels renames the titles that analysis captions and the Analysis window use; for example, Exact Mass can read "HRMS calc.". Existing captions pick up the new title the next time they update. The labels are saved with the document; Default restores a title.

Atom numbering offers α, β, γ; Show Atom ID paints each atom's internal index. The Character Map (Text ▸ Character Map) shows 256 characters of the current font per page, keeps the last 8 used and inserts into the open caption or label editor.

## Drawing illustrations

Choose **Shapes** beside Lasso, then select the shape in the Illustration toolbar. The [illustration gallery](../examples/illustrations.bond) includes lines, plain and rounded rectangles, ellipses, three bracket styles and three orbital diagrams. The toolbar also offers wavy and bold lines, arcs (90°, 120°, 180°, 270°), single brackets, parentheses and braces drawn end to end at any angle, daggers, and s, σ and sp-lobe orbitals, two sp3 lobes (with a small back lobe, or a single slim lobe), the d orbital along the axes and dxy between them, and two dz² orbitals (collar drawn as an ellipse or as a ring). Shift+T selects brackets and Shift+G orbitals. Click or drag from an atom to put an orbital on it (node at the atom; a click uses the bond length as the size). After you draw a bracket pair it stays selected with a **Repeat count / label** field. Closed shapes have a **Shadow** option, and orbitals have **Open**, **Shaded** and **Solid** buttons. Drag to size a shape or click to place one at the default size. Hold Shift for equal sides or 45° line increments. Each object stores a pen color, width and dash setting.

In **Polygon**, set 3–64 sides. Click to place a regular polygon or drag to stretch it. With one polygon selected, enable **Edit points** to drag vertices, click an edge to insert a point or Shift-click a point to remove it. Edits that cross edges are ignored. **Regularize** restores equal sides and angles.

Choose **Fill** for closed shapes. Adjust color, opacity and outline, or enable **Two phases** for alternating orbital colors. See [examples/fills.bond](../examples/fills.bond). Click inside a filled shape to select it. **To front** and **To back** change the order among illustrations. Molecular structures, arrows and captions remain above this layer.

Click an outline with **Select**. Drag it to move, or drag a blue corner to resize a single shape. Use **Object → Add Frame** to frame a molecule or group of objects (brackets, rectangles, an oval, or a rectangle or rounded rectangle with a shadow). The frame joins the selection so you can move everything together. It remains a separate object after deselection.

Choose **Lasso** in the palette and draw from empty space around the objects you want. Hold Shift to toggle membership. Captions use their anchor, arrows use both endpoints and shapes require their outlines inside the selection. Hold Alt when you start dragging to switch between lasso and rectangle.

Use .bond for editable illustrations or SVG, PNG and PDF for presentation. CDXML carries lines, rectangles, ovals, brackets, orbitals and polygons; MOL, SDF and SMILES still require removing illustrations. Brackets and orbital diagrams are visual annotations and do not change the molecular graph or analysis.

## Curves and the Pen tool

The last two entries of the **Drawing elements** flyout, the pen tools, draw and edit Bézier curves. With **Draw curve**, drag to start a curve, then press and drag at each new point; the drag direction sets the curve's handle and a plain click makes a corner. Click the first point to close the curve, or click the last point (or select something else) to finish. **Edit curve** selects a curve on click: drag a square anchor to move it, drag a round handle to reshape (the opposite handle follows), click empty space to add a segment. Alt+Shift+click an anchor with either pen removes that segment. The same editing works with **Select** when **Edit points** is on (Shift-click removes).

The **Curves** menu styles the selected lines, curves and shapes: Plain, Dashed, Bold, Doubled (two parallel strokes), Closed (joins the ends), Filled, Shaded (white-to-colour gradient) and Faded (a lighter tint), plus Full Arrow and Half Arrow (left or right) at the start or end. Choosing a checked style again turns it off. The arrowhead items also set the heads of selected arrows. Curves and their styles are saved in .bond and CDXML files.

## Colours, highlights and ring fills

Select atoms, bonds, arrows, captions or shapes and choose a colour from the **Colors** menu. **Foreground** returns to the document ink. **Other…** opens a colour picker; the colour is added to the document palette (up to 20 colours, shown in the menu). Every colour in use by the selection carries a check. A coloured atom colours its label; at an unlabeled carbon it colours the bond halves that meet there. Chemical symbols take the colour of their atom. Atom, bond and arrow colours are written to CDXML.

Pasting or inserting a drawing from another document (Paste, Paste Special, Insert File, a picture pasted back from Office) merges its colours into this document's palette in the same undo step. Black and the other document's foreground become this document's foreground. Other colours are added to the palette until it holds 20. After that, a new colour is replaced by the closest palette colour, or by the foreground if that is closer.

**By Element** colours the selected labels (all labels when nothing is selected) once with the periodic-table colours; relabeling later keeps the colour. Double-click an element in the periodic table to change its colour (saved in the preferences); a dot on each cell shows the current colour.

**Show Highlight Colors Toolbar** and **Show Ring Fill Colors Toolbar** (Colors menu) open small swatch windows. A highlight draws a halo under the selected atoms and bonds and survives Expand Label. A ring fill colours the inside of each selected ring and disappears when the ring is broken. **Custom…** picks another colour and **Remove** clears it.

## TLC plates

Press **g** over empty canvas (or pick the TLC button in the palette), then click for a 3-lane plate or drag a rectangle: the plate fills it with one lane per 40-point lane width. Clicking inside a plate with the TLC tool adds a spot in that lane at the clicked Rf. Alternatively open **Structure › TLC Plate** and choose **Insert N-lane plate**. The plate is placed beside the drawing and the **TLC plate** panel opens (reopen it with **Structure › TLC Plate › Plate editor…**). In the panel, set the eluent caption, plate size, origin and solvent-front positions, and toggle Rf labels, origin marks and lane labels. Each lane has a label, its spots and **Add spot at Rf**. Each spot has an Rf (0 at the origin, 1 at the solvent front), a size and an optional tail that streaks toward the origin. **Add lane** and **Remove lane** widen or narrow the plate by one lane. The calculator computes Rf = spot distance ÷ solvent-front distance from measured values.

With **Select**, drag a spot up or down to change its Rf, or drag the plate to move it. Right-click a plate to add, duplicate or delete the lane under the pointer, add a spot there, show or hide Rf values, the origin line, the solvent front and the border, open the plate editor, or delete the spot or plate. Plates are saved in .bond, CDX and CDXML files and included in SVG, PNG and PDF exports. MOL and SMILES ignore them.

Spot and lane gestures work with the Select tool and with the TLC tool:

- Ctrl+drag a spot to copy it. The copy lands in the lane under the pointer at the Rf where you release.
- Shift+drag a spot to reshape it. Horizontal motion sets its width. Vertical motion from the upper half sets its height; from the lower half it smears the spot into a streak toward the origin.
- Drag a lane label (below the plate) onto another lane to reorder the lanes.
- Erasing the last spot in a lane also removes that lane, unless it is the plate's only lane.

Right-click a spot for **Show Rf**, **Set Rf…** (type an exact value), **Delete Spot**, **Set Custom Spot…** (a picture file, reduced to 24 × 24 pixels and stored in the drawing), **Remove Custom Spot**, the styles Filled, Hollow, Dashed, Bold, Doubled and Hollow Doubled, and **Colors** (a colour for this spot, or **Plate Color** to follow the plate). The plate menu adds **Show Side Ticks** (short marks on both side edges at the origin and the solvent front), **Transparent** (no plate background) and **TLC Spots ▸** to restyle every spot at once. The plate editor also offers side ticks, transparency and a style for each spot. Styles, colours, custom spots, ticks and transparency are kept in .bond, CDXML and CDX files.

## Gel electrophoresis plates

Choose the gel tool from the chromatography flyout in the palette (the TLC button), or use **Structure › TLC Plate › Insert N-lane gel**. Click on empty canvas to place a 4-lane gel, or drag a rectangle to get one lane per 40-point width. Lane M, the first lane of a gel with two or more lanes, is a ladder with a band at each power of ten in the mass range, and each of those bands shows its size. Wells are drawn at the top of every lane and bands run downward. A band's distance is linear in the logarithm of its mass, so large molecules stay near the wells.

- Alt+click inside a lane with the gel tool to add a band there.
- Drag a band to move it along its lane. Ctrl+drag copies it into the lane under the pointer. Shift+drag changes its width and height.
- Drag a lane label (above the gel) onto another lane to reorder the lanes.
- The eraser removes a band, then the gel.

Right-click the gel for **Show Borders**, **Show Scale**, **Show Lane Labels**, **Transparent**, **Set Range…**, **Units ▸** (Mass, Log(Mass) or Distance), **Gel Bands ▸** (one style for every band), **Add Bands…**, **Add Lane**, **Duplicate Lane**, **Delete Lane** and **Delete Gel**. **Add Bands…** takes sizes separated by spaces in the current units, for example `10 50 100`, and adds them to the lane you right-clicked. A size outside the range is refused. **Set Range…** sets the scale ends in the current units. The defaults are 10 to 1,000,000 for Mass, 1 to 6 for Log(Mass) and 0 to 1 for Distance. When the mass range changes, bands keep their sizes if those still fit. Right-click a band for **Show Size**, **Set Size…**, **Delete Band**, **Set Custom Band…**, **Remove Custom Band**, the six styles and **Colors**.

Gels are saved in .bond, CDXML and CDX files and included in SVG, PNG, PDF and the other image exports.

## Tables and annotations

The Table tool sits in the palette group with the TLC plate, the gel plate and the reaction map. Drag a rectangle to get a 2 × 2 table that fills it, or click on empty canvas to open **Insert Table** and choose the number of rows and columns (up to 64 each). Click inside a table with the Table tool, or double-click a cell with **Select**, to edit that cell: type the text, set bold, italic and left, center or right alignment, and use **Next** (or Tab) and **Previous** to move between cells. Each cell is a caption, so its character styles are kept when you change the text.

With **Select** or the Table tool, drag a line between rows or columns to resize the row or column before it. Dragging the left or top border scales every column or row in proportion while the opposite edge stays in place. Drag inside the table to move it; the Eraser deletes it. Right-click a table for the cell under the pointer:

- **Edit Cell…** and **Borders…** (top, bottom, left, right, between rows, between columns)
- **Add Row Before/After**, **Add Column Before/After**, **Delete Row**, **Delete Column**
- **Clear Contents**, **Size To Fit Contents** (each column becomes as wide as its widest text plus a small margin, each row as tall as its tallest text)
- **Align** ▸ Left, Center or Right for all cells, **Delete Table** and **Annotate…**

Tables are saved in .bond, CDXML and CDX files and appear in SVG, PDF, PNG and EMF exports.

**Object ▸ Attach Data…** (also on the right-click menu of atoms, bonds and selections) attaches a data field to the selected atoms: a field name such as MP, a search operator, the data, an optional one-character tag and the side of the structure where the tag is drawn. The field is shown as a caption under the structure, for example "MP = 120 °C", and moves with it. Drag the caption to place it elsewhere. Right-click it for **Edit Attached Data…**, **Select Linked Objects** (the atoms it describes), **Position…** and **Delete Attached Data**. Attached data is written to molfiles as MDL data S-groups and to CDXML and CDX as object tags, and read back from both.

**Position…** places attached data, a linked analysis caption or a shown atom number exactly: at an angle (counted counter-clockwise from the right) and distance from the centre of what it describes, at an x/y offset from that centre, or at an absolute position, which no longer follows the structure. Attached data also offers the automatic place under the structure. **Select Linked Objects** on a linked caption selects the caption and its molecule.

**Annotate…** (Object menu, or the right-click menu of an atom, bond, caption, shape, arrow or table) stores keyword and content pairs on one object. Name, Description, Type and Other Info are always listed; **Add Keyword** adds your own and custom keywords can be deleted. Keywords left empty are not stored. **File ▸ Document Annotations…** (also on the canvas right-click menu) does the same for the whole drawing. Annotations are saved in .bond, CDXML and CDX files. When a drawing is added to your template library, its document Description (or Name) becomes the template's tooltip unless the template has its own note.

## Atom properties and explicit hydrogen bonds

Select an atom or group of atoms and choose **Atom**. Set formal charge, choose Auto or Fixed attached hydrogens, or assign a singlet, doublet or triplet. The [radical example](../examples/radicals.smi) shows three doublets and a fixed hydrogen count on iron. Analysis counts hydrogens whether drawn as separate atoms or included in the label.

**Expand hydrogens** draws H atoms and single bonds for attached hydrogens on selected heavy atoms. With no selection the command applies to the whole drawing. **Collapse hydrogens** folds ordinary terminal H atoms back into labels. It preserves isotopic, mapped, charged and radical hydrogens, H–H bonds and styled bonds. Undo restores the previous drawing.

Save .bond to preserve editing choices. CDX and CDXML use [radical multiplicity](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_Radical.htm) and [attached H counts](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_NumHydrogens.htm). V2000 uses valence and M RAD records. The SMILES importer infers a doublet for a single missing valence in the simple valence model. It leaves spin unspecified for two missing valences. SMILES export refuses explicit singlet and triplet assignments. Check unusual valences manually.

## Atom labels and nicknames

Any atom can carry label text. Press Enter over an atom, double-click it with a bond, ring or chain tool, or click it with the Text tool to type a label on the canvas. Esc, Enter or a click elsewhere commits; an empty label turns the atom back into carbon. Alt+Enter starts a new line, and F9 or F10 toggles subscript or superscript for the characters you type next. A triple-click with a bond tool, or a double-click with the Text tool, repeats the last label you typed.

Labels can be element symbols, nicknames such as Me, Ph, OMe, Boc, TBS or Ala, or formula labels such as CH2OH, CO2Me, NHBoc, 13CH3, NH3+ and CH(CH3)2. A label with one heavy atom (OH, NH2) becomes that element with automatic hydrogens. Labels drawn on the left of their bond read backwards (HO, HO2C, MeHN) and the bond meets the attachment symbol. Ac, Pr, Np, Am and Ts are nicknames only on atoms with one bond. Analysis, SMILES and CDX use the expanded atoms; CDXML and MOL keep the label with its expansion (nickname node, SUP S-group); unrecognised labels are flagged in Analyze.

The **Label** menu holds Choose nickname (also the `=` key; type to jump in the list), List nicknames, Expand label (replaces a label with atoms and bonds), Contract to label (the selection must have exactly one bond to the rest), Define nickname and a per-atom carbon label toggle. To define a nickname, mark its attachment with a `*` atom or flag the attachment atom with `.`, select the group (and the star), and give it a name. Definitions are saved in `%LOCALAPPDATA%\Bondpaper\nicknames.json`; you are warned when the name is an element symbol.

## Multicenter and variable attachments

Select the ring atoms of a π-ligand (or an allyl group) and choose **Structure › Add Multi-Center Attachment**: a `*` node appears at their centre and is selected; draw a bond from it to the metal. **Add Variable Attachment** does the same for a substituent that may sit on any one of the selected atoms (positional isomers); its bond stops at the ring edge. The node follows its atoms when they move, shows no label once bonded, and is not counted in the formula (a variable bond replaces one ring hydrogen). Ferrocene drawn this way reads C10H10Fe as one molecule. Clean Up and the chemical warnings leave these nodes and their atoms alone. CDXML and MOL V3000 keep the attachments; MOL V2000 leaves the nodes out and says so in the status bar.

## Query structures and substructure search

Select atoms and open **Query** in the atom bar. Set an element list such as C,N,O (tick **NOT** for an exclusion list) or a generic atom: **A** for any atom except H, **Q** for any heteroatom, **X** for any halogen. Further attributes are substituent count (exactly or up to n), ring membership or ring bond count, ring size, saturated or unsaturated, total H count and aromatic or aliphatic. To set a bond query, select both of its atoms and choose Single, Double, Triple, Any, S/D, S/A, D/A or Aromatic, and Ring or Chain topology. Lists show as the atom label. Other attributes show as small teal notes such as s2, Rg, r6, u and H1, and query bonds carry labels such as S/D. Queries are saved in .bond projects and drawn in SVG, PNG and PDF exports.

**Copy as SMARTS** copies the selection, or the whole drawing if nothing is selected. Drawn Kekulé rings that pass the 4n+2 rule are written as aromatic. **Find substructure…** (Query menu, or Structure) opens a search window that accepts SMARTS such as `[CX3]=O`, `[OH]`, `c1ccccc1` or `[$(*=O)]`. Click **From selection** to turn a drawn query into SMARTS, then leave **Skip the query atoms** ticked so the search ignores the query itself. Matching atoms are selected on the canvas, and each match is listed separately. The parser supports atoms, element lists, logical operators, recursive `$()`, H, D, X, v, R, r, x, charges, isotopes and aromatic or aliphatic atoms. Bonds can be - = # : ~ @. Branches, ring closures and dot-separated parts also work. Stereochemistry and reaction SMARTS are not supported. Rings are perceived as the smallest ring through each bond, an approximation of the SSSR. MOL V2000 and V3000 and CDXML keep query attributes, free sites, brackets and enhanced stereo, and read them back; CDX does not. The CDXML attribute names follow the published CDXML schema but have not been checked against ChemDraw.

## Free sites, stereo flags, enhanced stereo, polymers and R-groups

The **Query tools** row at the top of the Query menu holds four tools. **Free Sites**: click an atom to set `*0`, click again to raise it to `*9`, Alt+click to lower or remove it. A hotkeys XML file can bind `FREE_SITE` (value `+`, `-` or 0–9), `UPTO_SITE` or `EXACT_SITE` to an atom key. **Absolute**, **Racemic** and **Relative** place a stereo flag next to the nearest structure; a structure has one flag, and the flag stays in place if its atom is deleted. **Alternative Group** draws an `R1` box (drag for size); draw the alternatives inside, with attachment points, and set the occurrence, if-then and rest-H rule in **R-Logic…**. Label the root atom `R1`. With alternative groups, Save As MOL writes an RGfile.

**Enhanced Stereochemistry ▸** marks the selected stereocentres as abs or groups them as orN or &N; the next free number is used and the labels show beside the atoms. MOL V3000 and CDXML keep the groups.

Select a pair of brackets around atoms and use the **Bracket** submenu (or right-click the bracket) to choose the **Bracket Usage**, **Repeat Pattern**, **Flip Type** and **Define Average MW…**. A Multiple Group of n multiplies the formula and mass (H2O in a 3 group gives H6O3). Polymer brackets are written to MOL files as S-groups (for example `M  STY  1   1 SRU`). Brackets without a usage remain drawings and are not exported to MOL.

## Generic structures, link nodes and query indicators

Structure ▸ Expand Generic Structure turns a generic (Markush) drawing into the separate structures it stands for and opens them, laid out in a grid, in a new document. With atoms selected only their structures (and the alternative-group boxes) are expanded. The expansion handles:

- alternative groups: each R atom of the core takes each member of its box in turn; R-Logic occurrence, rest-H and if-then rules filter the results;
- variable attachments: the substituent is placed on each of the attachment's ring atoms that still has a hydrogen;
- repeat brackets: a Multiple Group n, or a bracket labelled with a count such as 3 or a range such as 1-3, repeats its contents (a bracket labelled n cannot be counted and is left as drawn);
- link nodes: an atom with a repeat range is repeated in its chain, and the chain is tidied up;
- wavy bonds: at an sp3 atom they become a wedge and a hash; at a double bond they give both geometric isomers.

The new document holds at most 500 structures; the status bar says when there are more. Structure ▸ Expand Generic Structure to SDF… writes every structure to an SDF file with no limit. A progress window shows how far it has got; Cancel stops it and keeps the structures already written, so the file stays valid. Above about 10,000 structures it asks before starting.

A link node is an atom that stands for a repeated unit, as in [CH2]3-7. Right-click the atom and choose Link Node ▸ with a range, or set the range in Atom Properties. The atom is drawn between brackets with the range at the lower right. MOL V3000 writes LINKNODE lines, MOL V2000 writes M  LIN (the maximum only), and CDXML writes LinkCountLow and LinkCountHigh.

The atom context menu and Atom Properties also set three query properties:

- Translation (Equal, Broad, Narrow, Any), shown as T=, Tb, Tn or T*;
- Isotopic Abundance (Any, Natural, Enriched, Deficient, Nonnatural);
- Abnormal Valence (Allowed or Not Allowed), shown as AbV or NoAbV.

They are kept in .bond and CDXML files; MOL files have no fields for them. Show Query Indicator in the atom and bond context menus hides or shows an object's teal query notes, and Show Reaction Indicator on a bond does the same for its reaction-centre note (Rxn, Rxn ± for make/break, Rxn Δ for change).

Insert Generic Label ▸ offers A, Q, M, X and R, then submenus with the Reaxys-style generics: the "or H" forms (AH, QH, MH, XH), any group (G, GH, G*, GH*), acyclic groups (ACY, ABC, AYL, ALK, AEL, AHC, AOX and their H forms) and cyclic groups (CYC, CBC, ARY, CAL, CEL, CHC, HAR, CXX and their H forms). These generics show as the atom label and are written to MOL and CDXML. You can add your own entries in %APPDATA%\Bondpaper\generic_nicknames.txt: one label per line (a tab separates an optional description), a line -Name opens a submenu, a line with only - closes it, and text between two ; characters is shown as superscript.

The palette has a Query tools button whose flyout holds Free Site, Alternative Group, the Absolute, Racemic and Relative flags, and Reaction Map. The Multiple bonds flyout also holds the Any, S/D, S/A and D/A query bonds; clicking a bond with one of them makes it that query bond.

## Periodic table

Click **Table**, choose View ▸ Periodic Table or press Ctrl+Shift+T. Double-click an element to set its Color by Element colour. Search by element name, symbol or atomic number. Enter an isotope as 65Cu or Cu-65, or choose one from the list. The picker covers 118 elements and 3,352 isotope records. **Draw element** activates a placement tool. **Replace selected** changes the selected atoms in one undo step, retaining bonds, charges and map numbers. Check their valences and mappings after replacement.

Open [the element example](../examples/elements.smi) to inspect charged and isotope-labeled atoms. The editor uses [CIAAW 2024 abridged atomic weights](https://ciaaw.org/abridged-atomic-weights.htm) for unlabeled elements. Different tables can produce small differences in molar mass. Where there is no standard weight, specify an isotope to calculate mass. Asterisks in the isotope list flag estimated masses. The picker indicates which elements need explicitly drawn hydrogens. The editor does not infer coordination chemistry.

The numeric tables ship inside the executable. To rebuild them from the public sources, run `python tools/periodic_data.py` from the project root. This optional script caches downloaded source pages under target.

## Isotope labels and analysis

Select one or more atoms of the same element, then choose Isotope. Pick a mass number or restore natural abundance. Open [the labeled example](../examples/isotopes.smi), choose Analyze, and expand Isotope distribution to view or copy the peak table.

Exact mass uses the most abundant isotope of each unlabeled element and the assigned isotope for labeled atoms. The calculation uses neutral atomic masses without charge correction. The theoretical distribution includes implicit hydrogens, assumes independent natural abundances and groups peaks of the same nominal mass by weighted centroid. It supports up to 512 atoms. Display and copy omit peaks below 0.01% of the maximum. Data come from [NIST isotopic compositions](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&ascii=ascii2&isotype=all). Binary isotope records use the [CDX property table](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TableOfProperties.htm).

## Arrows

Choose Arrow or press A over blank space. The style list holds the arrow catalog: solid, bold, dashed, one-sided (left or right half head), resonance and no-go (cross or hash) arrows in large, medium and small sizes; equilibrium and unbalanced equilibrium; hollow block arrows; retrosynthetic and dipole arrows; arcs of 90°, 120°, 180° and 270° clockwise or counter-clockwise with a full head, a half head or two heads; and electron- and radical-pushing arrows. Head (solid, hollow, angled), size and **Both ends** apply to the selected arrows or to the next one drawn. Drag snaps to 15° unless Alt is held.

* Click an existing arrow with the Arrow tool to reset it to the tool's style (its length is kept). Click an unmodified arrow to reverse it.
* Hold Shift while starting a drag at an arrow's end or middle to start a connected arrow there.
* Select one arrow to show its handles: drag an end to change length and angle (15° steps, Alt for free), drag the diamond at the head to resize the head, and drag the middle circle to bend any single-shaft arrow into an arc (the angle is shown). **Straighten** removes the arc. Alt-drag an end of an equilibrium arrow to shorten that half only.
* With **Electron pushing** or **Radical pushing**, drag from an atom or bond to an atom or bond. The ends snap beside the atoms or to the bond centres and stay linked: moving the structure re-routes the arrow, and hovering it highlights the linked atoms and bonds. Deleting a linked atom detaches that end.
* Select a molecule and press Ctrl+Right, Ctrl+Left, Ctrl+Up or Ctrl+Down to add a forward arrow in that direction and a copy of the molecule after it. The copy is selected.

See [the original nine styles](../examples/arrows.bond). Project files preserve every style, arc and link. CDXML arrow exchange is experimental and follows the [property reference](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TableOfProperties.htm); links to atoms and bonds are kept in Bondpaper attributes that other programs ignore. External applications may interpret curvature and head settings differently.

## Reaction plus signs

Clean Up Reaction (Ctrl+Shift+X) writes the "+" between neighbouring reactants or products as a symbol object rather than a caption, so it is not text that can be edited by accident. A plus sign is selected by clicking it, moves with a marquee or lasso selection, copies, pastes and deletes like any other object, and travels through CDXML. Plain "+" captions in an older drawing are accepted and replaced the next time the scheme is cleaned up.

## Chemical symbols

Press Shift+E or choose a symbol under **SYMBOLS** in the palette. Click an atom, or near one (within a bond length), to attach the symbol to the nearest atom; drag from the atom to choose the side. Circled and plain plus/minus change the atom's charge, radical cation and anion change the charge and add a radical, and the radical dot adds a radical, so the formula, mass and hydrogen count follow (a circled plus on the N of NH3 gives four hydrogens and charge +1). Charge and radical symbols replace the usual charge text. Lone pairs (Alt+click for a bar), H-dot and H-dash, numbered attachment diamonds, star and wavy attachment marks and polymer beads are drawn only. Symbols move with their atom; drag a symbol to move it around its atom. Erasing a symbol undoes its charge or radical.

## Multiple reaction steps

Open [the two-step example](../examples/steps.bond) and choose Analyze. Pick a step or select a reaction arrow on the drawing. The panel uses forward, equilibrium and dashed arrows in drawing order. Arrange parallel steps end to end with intermediates between arrows. Rows are separated by their centerlines. Nonparallel steps, overlapping shafts or ambiguous molecule placement can prevent analysis.

Choose an input species and enter its amount in mmol or mg. The yield slider scales all predicted product amounts. Copy table provides tab-separated values. Each arrow retains its settings in .bond projects and undo history. By default, each step scales independently from one reactant.

## Limiting reagents and linked yields

Open [the linked example](../examples/linked.bond) and choose **Analyze**. Step 1 has 4 mmol available after purity correction and 6 mmol of the second reactant. The first reactant limits the balanced amount to 4 mmol. At 80% yield, step 2 receives 3.2 mmol. Its 2-to-1 ratio and 75% yield give 1.2 mmol of each product.

Enable **Individual reactant amounts** for a step to enter mmol, mg, or mL with concentration in mol/L. Purity scales the available amount in all three cases. The smallest available amount divided by its coefficient sets the reaction extent. Ties are marked together. Excess assumes full conversion of the limiting reactant. The yield slider scales all products equally. These are estimates from the entered balance and assumptions.

Choose **From step** in a reactant's unit list to use the entire estimated output of a shared intermediate. Draw that molecule once between two arrows. The link follows the drawing, even when steps are created out of order. Splitting a product across branches is unsupported. Use **Copy all step amounts** for a tab-separated table. Switching back to a single basis keeps individual entries in the project. Reversing an arrow clears its individual entries. After editing a structure, check the formula and reactant order and reset entries as needed. Equal-formula isomers cannot be distinguished by the input validation.

## Stoichiometry grid

Select a reaction arrow (or an atom of the reaction) and choose **Structure › Analyze Stoichiometry**, the **Stoich** button on the Structure toolbar, or Analyze Stoichiometry in an arrow's right-click menu. A table appears under the reaction with one row per species of that step and the columns MW, Limiting, Mass (g), Equiv., mmol, % wt, Volume (mL), Molarity, Density and the theoretical product yield.

Double-click a cell in Mass, Equiv., % wt, Molarity or Density to type a value, and double-click the Limiting cell of a reactant to make it the limiting reagent. Everything else is recalculated from the balanced equation: entering the limiting reagent's sample mass fills moles and equivalents for every row and the theoretical yield of each product, a reactant with a typed mass shows its own equivalents, and the remaining reactants follow their balanced ratio. Percent by weight scales a typed sample mass, molarity gives the volume of a solution, and a density gives the volume of a liquid. The limiting mass also sets the reaction amounts shown in the Analyze panel.

Right-click the grid for Hide Row, Hide Column, Show All, Set Limiting, Select Reaction Component (which selects that species on the drawing) and Delete Grid. Hidden rows and columns are saved with the document. The grid hangs from its arrow: it moves, prints and exports with the reaction, it goes away when the arrow is deleted, and the eraser removes it. CDXML export writes it as a table of cells.

## Mass fragmentation

Press **K** or pick Mass Fragmentation in the Fragmentation group of the tool palette, then drag a line across the bonds to break. The crossed bonds break homolytically for analysis only: the drawing is unchanged, and each resulting piece gets a caption with its formula and exact mass. Cutting the C–C bond of ethanol gives "CH3 15.0235" on one side and "CH3O 31.0184" on the other. A cut that only opens a ring leaves one piece and one label.

The cut line disappears when the mouse is released. Hold **Alt** while dragging for a curved cut that stays on the drawing as a curve. The labels are ordinary captions, so they can be moved, restyled or deleted.

## Synthesis and retrosynthesis cuts

The same palette group holds the Synthesis and Retrosynthesis tools. Drag across the bonds of a product to disconnect it.

Retrosynthesis keeps the product where it is and places a retrosynthetic arrow and the precursors to its right; synthesis places the fragments first, then a forward arrow, then the product. Open valences are capped with hydrogen, except that an acyl bond to oxygen, nitrogen or sulfur is disconnected hydrolytically, so cutting the ester bond of ethyl acetate gives acetic acid and ethanol. The scheme is a normal reaction: the Analyze panel, reaction mapping and the exchange formats read it, with the precursors as the reactants of a retrosynthetic step. A scheme whose by-product is not drawn (water, for an esterification) lays out but will not balance until you add it.

## Atom maps and reaction exchange

Open [the mapped example](../examples/mapped.smi) and choose **Analyze → Atom maps and changes**. The example omits a byproduct deliberately. The panel still identifies the change in bond order between atoms 2 and 3. It compares radical states, formal charges and bonds between paired, explicitly drawn atoms. Stereochemistry and implicit hydrogen changes are outside this comparison.

With Select active, click one atom and Shift-click its counterpart across the arrow. Choose **Map**, set a positive number and click **Assign**. Each number can occur once per side for this analysis. Partners must have the same element and isotope. Use Clear selected or Clear all maps to remove numbers. Undo restores the previous assignment.

The **Reaction map** tool (palette TLC button flyout, or **Map → Reaction map tool**) maps by dragging: drag from a reactant atom to the matching product atom (either direction) to give both the next free number. The rest of the step is then mapped automatically around your pairs, so a couple of drags usually finish the job; your own pairs are never changed by automatic mapping. Drag from a mapped atom to empty space to remove that pair. Hovering a mapped atom rings its partner. **Structure ▸ Map Reaction Atoms** (or **Map → Map whole scheme**) maps every step of the selected scheme, or of the whole drawing, at once; an atom keeps its number through intermediates. **Structure ▸ Clear Reaction Map** removes the scheme's maps.

RDfiles (.rdf, the reaction database exchange format) open, insert and paste. Each record, reaction or molecule, gets its own row, top to bottom. Its data fields appear under it as captions of the form `NAME: value` (for example `RXN:YIELD: 85`), and registry numbers appear as `RIREG: 12` and similar. A value that is itself a structure is shown as its SMILES. File ▸ Export ▸ RDfile writes every reaction arrow as a reaction record and every structure outside a reaction as a molecule record, in reading order. Each caption line becomes a data field of the nearest record; a line without `NAME: ` is written as a COMMENT field. A drawing read from an RDfile therefore writes back with its records and fields. RGfiles (.rgf, R-group files) open into alternative groups. File ▸ Export ▸ RGfile writes one, also for a drawing without R-groups.

**Suggest pairs for step** matches unique elements and isotopes first, then looks for unique matches with the same mapped neighbors. It preserves existing labels. Review the suggestions manually, especially when a diagram omits species or includes rearrangements. In a sequence, check each step after changing a shared intermediate.

## Reaction numbering, interpretation and reaction-centre marks

**Structure ▸ Autonumber Reaction** puts a bold compound number centered under every reactant and product of the selected scheme (or all schemes), left to right and top to bottom. A compound drawn twice keeps one number; reagents over and under arrows are not numbered. Pick 1, 2, 3 / I, II, III / i, ii, iii / a, b, c / A, B, C and the first value in **Structure ▸ Reaction Numbering** (saved with the document). The numbers move with their molecules and go when a molecule is deleted; running the command again renumbers, and **Clear Reaction Numbers** removes only these numbers.

**View ▸ Show Reaction Interpretation** shows how a reaction is read: while you hover it, reactants are tinted red, products magenta, objects above the arrow cyan and below it blue. The tint is never printed or exported.

Right-click a bond for **Reaction Center** (Center, Make/Break, Change, Make and Change, Not Center, Not Modified, Unmapped) and an atom for **Reaction Stereo** (Inversion, Retention, Exact Change). The marks are saved in .bond, MOL/RXN (V2000 and V3000) and CDXML; they are not drawn on the canvas.

The editor reads and writes two-sided [reaction SMILES](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html) and [V2000 RXN](https://kb.chemaxon.com/display/lts-europium/mdl-molfiles-rgfiles-sdfiles-rxnfiles-rdfiles-formats.md) with a single forward arrow. Omit agents and annotations. Import lays out the two sides again. V2000 map numbers range from 1 to 999. Projects and SMILES accept 1 to 65535. CDX and CDXML export require clearing maps first. Save a .bond project to retain layout and amount settings.
