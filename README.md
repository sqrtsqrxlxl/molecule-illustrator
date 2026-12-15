# molecule-illustrator
I rewrote [Redacted] in Rust because why not

Thank you, Codex.

## Bondpaper for Windows

Bondpaper is the working name of this independent Rust chemical drawing editor. Development is ongoing. See [feature coverage and known gaps](PARITY.md).

### Build and launch

Install Rust through rustup and the MSVC C++ build tools. The project pins its Rust toolchain. The release script remaps local paths in generated code, builds the executable and runs the tests.

```powershell
.\build.ps1
.\target\release\bondpaper.exe
```

The standalone executable accepts one or more file paths. For an example, open [aspirin.smi](examples/aspirin.smi).

### Using the editor

- Click or drag to draw bonds. Hold Alt for free length and angle. Click near the outside of a bond with a ring tool to fuse a ring.
- Press Esc for selection. Drag a box around atoms, double-click an atom for its component, or drag a selection to move it. Right-click to erase. Hold Space to pan. Scroll to zoom and press Home to fit.
- Hover an atom and press O, N, C, S, H, B for bromine, Shift+B for boron, or L for chlorine. Plus and minus adjust charge. Over a bond, use 1–3 for order, W or H for wedges, D for dashed, Y for wavy, B for bold, A for benzene, or 4–8 for other rings.
- Use Edit for cleanup, rotation, mirroring, SMILES insertion and copying. Structure copy and paste use an in-app buffer. Copy as SMILES writes system clipboard text.
- Save as .bond to keep editable objects. Import or export subsets of .cdx, .cdxml, .mol (V2000), .rxn (V2000) and .smi (one molecule or reaction string). Export .svg for vector illustrations. Keep original files, especially those with stereo, annotations or advanced data.

### Test

```powershell
cargo test --release --locked
cargo clippy --release --all-targets --locked -- -D warnings
```

The build and tests use independently authored code, generated structures and original examples. No proprietary installation or native assets are required.

### Analysis and collections

Analyze lists disconnected molecules. Choose one to see inferred formula, approximate molar mass, formal charge and mass percentages. Enable temporary atom indices to match warnings to the drawing. The bottom strip summarizes everything on the canvas.

SDF import lays out up to 256 V2000 records as 2D structures. Record metadata, names, 3D coordinates and original record boundaries are omitted. SDF export writes each connected component as a separate record, so a salt can split across records.

### Atom numbering

Choose **Numbers** and click atoms in order. Shift-click clears a number. Use **Number selected** or **Number all** for a sequence in document order. Set a starting value, prefix, suffix, decimal, letter or Roman style (decimal above 3999). You can reverse a batch, skip explicit hydrogens or restart per molecule. A sequence skips labels already in use outside the batch. Select one atom before opening Numbers to set a custom label such as `2a` or `3′`.

Use **Select** to drag a number independently. **Reposition** restores automatic placement. Numbers stay with atoms during edits and are independent of reaction mapping and the temporary analysis indices. Try [numbered.bond](examples/numbered.bond).

Save as .bond to retain manual offsets. CDXML carries [AtomNumber](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_AtomNumber.htm) and [ShowAtomNumber](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_ShowAtomNumber.htm). Binary CDX supports ASCII labels here. Chemical text exports omit these annotations.

### Templates

Choose Templates for built-in groups and ring systems. Hover over a named fragment for a preview. Enter a name and click **Add from drawing** to save selected atoms and bonds, or the whole structure if no atoms are selected. Captions, figures and arrows stay in the drawing.

**My templates** is shared across tabs and restarts. Rename or remove entries here. On Windows the library lives in `%LOCALAPPDATA%\Bondpaper\templates.bondlib`. Use **Export** to back it up and **Import** to merge a library. An exact duplicate is skipped. If two different entries share a name, the merge stops without changing the library. Use **Reload** after editing in another window. Libraries support up to 1,000 templates and 16 MiB.

Click a template and place it on the canvas. Drag to choose orientation. Placing a fragment's star on an atom connects the fragment there. All default templates are generated from chemical notation or geometry.

The importer expands single-port nested fragments. The More menu includes an R label, an N/O element list and a carbon doublet marker. Use .bond or CDXML for query labels. Unresolved queries disable mass estimates.

### Reactions and images

Open [the example reaction](examples/reaction.cdxml) and select Analyze. For a single arrow, the panel assigns each molecule by its center relative to the endpoints, checks atom and formal-charge conservation and solves for a unique positive integer ratio. The mmol control scales theoretical amounts. This checks the algebra only. It cannot determine chemical feasibility, yield or conditions.

Use Export for a transparent 3x PNG or Edit → Copy as image for a white background. The rasterizer uses system fonts.

### Documents

Open several files together or drop files onto the editor. Ctrl+N creates a tab. Ctrl+Tab switches tabs and Ctrl+W closes the current drawing. Each document has separate undo history. The internal clipboard is shared across tabs.

### Drawing style and print layout

Style controls line width, multiple-bond spacing, ink, atom and caption sizes, visible carbons, and PNG scale. These options are saved in .bond. Export PDF creates a single vector page. Choose A4, US Letter, or drawing bounds. Fixed pages support orientation and margins in points. Larger drawings shrink to fit.

Box-select atoms, captions and arrows together. Shift-click toggles individual objects. Drag a selection to move it, use arrow keys to nudge by one unit or Shift+arrows for ten, and press Ctrl+D to duplicate. Drag the end of a single arrow to resize or redirect it.

### Formatted captions

Choose **Text** or press **T**, then click the canvas. Click an existing caption with Text or double-click it with Select to edit. Enter inserts a new line. Use Ctrl+Enter or Apply to commit the changes together, or Esc to cancel.

Select characters to format them. With no selection the controls affect the whole caption. Use bold, italic, underline, size, color, subscript or superscript. Alignment applies to the entire caption. **Formula** lowers digits and raises plus and minus signs. It is a formatting shortcut for simple formulas. Select isotope numbers or charge magnitudes separately and choose Superscript where needed.

See [the caption example](examples/captions.bond). Editable captions are stored in .bond and exported to SVG, PNG and PDF. CDXML exchange implements a subset of [text runs](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/DataType/CDXString.htm) and [justification](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Justification.htm). Imported typefaces are normalized. Font availability can affect spacing and symbol coverage. The Windows editor uses installed Arial and Segoe UI Symbol when available.

### Drawing illustrations

Choose **Shapes** beside Lasso, then select the shape in the Illustration toolbar. The [illustration gallery](examples/illustrations.bond) includes lines, plain and rounded rectangles, ellipses, three bracket styles and three orbital diagrams. Drag to size a shape or click to place one at the default size. Hold Shift for equal sides or 45° line increments. Each object stores a pen color, width and dash setting.

In **Polygon**, set 3–64 sides. Click to place a regular polygon or drag to stretch it. With one polygon selected, enable **Edit points** to drag vertices, click an edge to insert a point or Shift-click a point to remove it. Edits that cross edges are ignored. **Regularize** restores equal sides and angles.

Choose **Fill** for closed shapes. Adjust color, opacity and outline, or enable **Two phases** for alternating orbital colors. See [examples/fills.bond](examples/fills.bond). Click inside a filled shape to select it. **To front** and **To back** change the order among illustrations. Molecular structures, arrows and captions remain above this layer.

Click an outline with **Select**. Drag it to move, or drag a blue corner to resize a single shape. Use **Edit → Enclose selection** to frame a molecule or group of objects. The frame joins the selection so you can move everything together. It remains a separate object after deselection.

Press **L** to activate Lasso and draw from empty space around the objects you want. Hold Shift to toggle membership. Captions use their anchor, arrows use both endpoints and shapes require their outlines inside the selection. Press Esc to return to rectangular selection.

Use .bond for editable illustrations or SVG, PNG and PDF for presentation. Chemical exports currently require removing illustrations. Brackets and orbital diagrams are visual annotations and do not change the molecular graph or analysis.

### Atom properties and explicit hydrogen bonds

Select an atom or group of atoms and choose **Atom**. Set formal charge, choose Auto or Fixed attached hydrogens, or assign a singlet, doublet or triplet. The [radical example](examples/radicals.smi) shows three doublets and a fixed hydrogen count on iron. Analysis counts hydrogens whether drawn as separate atoms or included in the label.

**Expand hydrogens** draws H atoms and single bonds for attached hydrogens on selected heavy atoms. With no selection the command applies to the whole drawing. **Collapse hydrogens** folds ordinary terminal H atoms back into labels. It preserves isotopic, mapped, charged and radical hydrogens, H–H bonds and styled bonds. Undo restores the previous drawing.

Save .bond to preserve editing choices. CDX and CDXML use [radical multiplicity](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_Radical.htm) and [attached H counts](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/properties/Atom_NumHydrogens.htm). V2000 uses valence and M RAD records. The SMILES importer infers a doublet for a single missing valence in the simple valence model. It leaves spin unspecified for two missing valences. SMILES export refuses explicit singlet and triplet assignments. Check unusual valences manually.

### Periodic table

Click **Table** or use Ctrl+P. Search by element name, symbol or atomic number. Enter an isotope as 65Cu or Cu-65, or choose one from the list. The picker covers 118 elements and 3,352 isotope records. **Draw element** activates a placement tool. **Replace selected** changes the selected atoms in one undo step, retaining bonds, charges and map numbers. Check their valences and mappings after replacement.

Open [the element example](examples/elements.smi) to inspect charged and isotope-labeled atoms. The editor uses [CIAAW 2024 abridged atomic weights](https://ciaaw.org/abridged-atomic-weights.htm) for unlabeled elements. Different tables can produce small differences in molar mass. Where there is no standard weight, specify an isotope to calculate mass. Asterisks in the isotope list flag estimated masses. The picker indicates which elements need explicitly drawn hydrogens. The editor does not infer coordination chemistry.

The numeric tables ship inside the executable. To rebuild them from the public sources, run `python tools/periodic_data.py` from the project root. This optional script caches downloaded source pages under target.

### Isotope labels and analysis

Select one or more atoms of the same element, then choose Isotope. Pick a mass number or restore natural abundance. Open [the labeled example](examples/isotopes.smi), choose Analyze, and expand Isotope distribution to view or copy the peak table.

Exact mass uses the most abundant isotope of each unlabeled element and the assigned isotope for labeled atoms. The calculation uses neutral atomic masses without charge correction. The theoretical distribution includes implicit hydrogens, assumes independent natural abundances and groups peaks of the same nominal mass by weighted centroid. It supports up to 512 atoms. Display and copy omit peaks below 0.01% of the maximum. Data come from [NIST isotopic compositions](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&ascii=ascii2&isotype=all). Binary isotope records use the [CDX property table](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TableOfProperties.htm).

### Arrows

Choose Arrow or press A over blank space. Use the style list to choose a reaction or annotation arrow. Select an existing arrow to change its style, reverse it or flip a curve. Drag a curved arrow's midpoint to adjust the bend. See [all nine styles](examples/arrows.bond). Project files preserve these controls. CDXML arrow exchange is experimental and follows the [property reference](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TableOfProperties.htm). External applications may interpret curvature and head settings differently.

### Multiple reaction steps

Open [the two-step example](examples/steps.bond) and choose Analyze. Pick a step or select a reaction arrow on the drawing. The panel uses forward, equilibrium and dashed arrows in drawing order. Arrange parallel steps end to end with intermediates between arrows. Rows are separated by their centerlines. Nonparallel steps, overlapping shafts or ambiguous molecule placement can prevent analysis.

Choose an input species and enter its amount in mmol or mg. The yield slider scales all predicted product amounts. Copy table provides tab-separated values. Each arrow retains its settings in .bond projects and undo history. By default, each step scales independently from one reactant.

### Limiting reagents and linked yields

Open [the linked example](examples/linked.bond) and choose **Analyze**. Step 1 has 4 mmol available after purity correction and 6 mmol of the second reactant. The first reactant limits the balanced amount to 4 mmol. At 80% yield, step 2 receives 3.2 mmol. Its 2-to-1 ratio and 75% yield give 1.2 mmol of each product.

Enable **Individual reactant amounts** for a step to enter mmol, mg, or mL with concentration in mol/L. Purity scales the available amount in all three cases. The smallest available amount divided by its coefficient sets the reaction extent. Ties are marked together. Excess assumes full conversion of the limiting reactant. The yield slider scales all products equally. These are estimates from the entered balance and assumptions.

Choose **From step** in a reactant's unit list to use the entire estimated output of a shared intermediate. Draw that molecule once between two arrows. The link follows the drawing, even when steps are created out of order. Splitting a product across branches is unsupported. Use **Copy all step amounts** for a tab-separated table. Switching back to a single basis keeps individual entries in the project. Reversing an arrow clears its individual entries. After editing a structure, check the formula and reactant order and reset entries as needed. Equal-formula isomers cannot be distinguished by the input validation.

### Atom maps and reaction exchange

Open [the mapped example](examples/mapped.smi) and choose **Analyze → Atom maps and changes**. The example omits a byproduct deliberately. The panel still identifies the change in bond order between atoms 2 and 3. It compares radical states, formal charges and bonds between paired, explicitly drawn atoms. Stereochemistry and implicit hydrogen changes are outside this comparison.

With Select active, click one atom and Shift-click its counterpart across the arrow. Choose **Map**, set a positive number and click **Assign**. Each number can occur once per side for this analysis. Partners must have the same element and isotope. Use Clear selected or Clear all maps to remove numbers. Undo restores the previous assignment.

**Suggest pairs for step** matches unique elements and isotopes first, then looks for unique matches with the same mapped neighbors. It preserves existing labels. Review the suggestions manually, especially when a diagram omits species or includes rearrangements. In a sequence, check each step after changing a shared intermediate.

The editor reads and writes two-sided [reaction SMILES](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html) and [V2000 RXN](https://kb.chemaxon.com/display/lts-europium/mdl-molfiles-rgfiles-sdfiles-rxnfiles-rdfiles-formats.md) with a single forward arrow. Omit agents and annotations. Import lays out the two sides again. V2000 map numbers range from 1 to 999. Projects and SMILES accept 1 to 65535. CDX and CDXML export require clearing maps first. Save a .bond project to retain layout and amount settings.
