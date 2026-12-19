//! Command registry (shared contract C3).
//!
//! Every menu command is a [`Cmd`]. [`accel`] gives its Windows accelerator,
//! matching ChemDraw's default bindings, [`lookup`] maps a key press back with
//! exact modifier matching, and [`Editor::exec`] runs it. Other work packages
//! add variants (add-only) and implement their bodies in their own files.
use crate::{
    captions::{Caption, Face},
    context_menu::Target,
    editor::{Editor, Tool},
    model::Doc,
    selection::Selection,
};
use eframe::egui::{self, *};
use emath::Vec2 as V;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Menu {
    File,
    Edit,
    View,
    Object,
    Structure,
    Text,
    Curves,
    Colors,
    Window,
    Help,
}
impl Menu {
    pub const ALL: [Self; 10] = [
        Self::File,
        Self::Edit,
        Self::View,
        Self::Object,
        Self::Structure,
        Self::Text,
        Self::Curves,
        Self::Colors,
        Self::Window,
        Self::Help,
    ];
    pub fn title(self) -> &'static str {
        match self {
            Self::File => "File",
            Self::Edit => "Edit",
            Self::View => "View",
            Self::Object => "Object",
            Self::Structure => "Structure",
            Self::Text => "Text",
            Self::Curves => "Curves",
            Self::Colors => "Colors",
            Self::Window => "Window",
            Self::Help => "Help",
        }
    }
    /// Alt+letter that opens the menu, and the index of the underlined letter.
    pub fn mnemonic(self) -> (Key, usize) {
        match self {
            Self::File => (Key::F, 0),
            Self::Edit => (Key::E, 0),
            Self::View => (Key::V, 0),
            Self::Object => (Key::O, 0),
            Self::Structure => (Key::S, 0),
            Self::Text => (Key::T, 0),
            Self::Curves => (Key::U, 1),
            Self::Colors => (Key::C, 0),
            Self::Window => (Key::W, 0),
            Self::Help => (Key::H, 0),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cmd {
    // File
    New,
    Open,
    Close,
    Save,
    SaveAs,
    PageSetup,
    Print,
    Preferences,
    Exit,
    // Edit
    Undo,
    Redo,
    Repeat,
    Cut,
    Copy,
    CopyCdxml,
    CopySmiles,
    CopyMolV3000,
    CopyMolfile,
    CopyHelm,
    CopyImage,
    Paste,
    PasteSmiles,
    PasteMol,
    PasteHelm,
    Clear,
    SelectAll,
    InvertSelection,
    // View
    ActualSize,
    ShowDocument,
    Magnify,
    Reduce,
    Rulers,
    Crosshair,
    Grid,
    InfoWindow,
    PeriodicTable,
    ChemicalProperties,
    NmrWindow,
    AnalysisPanel,
    Palette,
    AtomBar,
    // Object
    FixedLengths,
    FixedAngles,
    Group,
    Ungroup,
    Join,
    BringToFront,
    SendToBack,
    Rotate180H,
    Rotate180V,
    FlipH,
    FlipV,
    Rotate,
    Scale,
    AlignLeft,
    AlignHCenter,
    AlignRight,
    AlignTop,
    AlignVCenter,
    AlignBottom,
    DistributeH,
    DistributeV,
    CenterOnPage,
    // Structure
    CleanUpStructure,
    CleanUpReaction,
    ToggleAromatic,
    ExpandHydrogens,
    CollapseHydrogens,
    ShowStereo,
    NameToStructure,
    StructureToName,
    FindSubstructure,
    InsertSequence,
    CheckStructure,
    ToggleHydrogens,
    ShowWarnings,
    // Text
    Plain,
    Bold,
    Italic,
    Underline,
    Formula,
    Subscript,
    Superscript,
    FlushLeft,
    Centered,
    FlushRight,
    // Curves
    CurvePlain,
    CurveDashed,
    CurveBold,
    CurveFilled,
    ReverseArrow,
    // Colors
    ColorByElement,
    ColorBlack,
    ColorRed,
    ColorBlue,
    ColorGreen,
    ColorOrange,
    ColorPurple,
    ColorGray,
    // Window
    Minimize,
    // Help
    Shortcuts,
    About,
    // Object (WP4)
    IntegralGroup,
    // Application shell (WP-D)
    Revert,
    InsertFile,
    ListNicknames,
    AtomProperties,
    BondProperties,
    ExpandLabel,
    ContractLabel,
    DefineNickname,
    HelpContents,
    ToolbarGeneral,
    ToolbarStyle,
    ToolbarObject,
    ToolbarStructure,
    ZoomOther,
    // Structure (WP-H)
    AddMultiCenterAttachment,
    AddVariableAttachment,
    // Curves (WP-C)
    CurveDoubled,
    CurveClosed,
    CurveShaded,
    CurveFaded,
    ArrowStartFull,
    ArrowEndFull,
    HalfStartLeft,
    HalfStartRight,
    HalfEndLeft,
    HalfEndRight,
    // Colors (WP-C)
    ColorForeground,
    ColorOther,
    HighlightBar,
    RingFillBar,
    // Text (WP-B)
    Justified,
    StackedAbove,
    Automatic,
    Font,
    SizeOther,
    LineSpacing,
    InterpretChemically,
    CharacterMap,
    ShowAtomId,
    // Exchange (WP-A)
    CopyInchi,
    CopyInchiKey,
    PasteInchi,
    PasteFastaPeptide,
    PasteFastaDna,
    PasteFastaRna,
    PasteBiopolymer,
    // Reactions (WP-F)
    AutonumberReaction,
    ClearReactionNumbers,
    MapReactionAtoms,
    ClearReactionMap,
    ShowReactionInterpretation,
    // Names (R4-1)
    AddToDictionary,
    // Exchange extras (R4-8)
    CopyHelmNatural,
    // Reaction work objects (R4-2)
    AnalyzeStoichiometry,
    // Queries (R4-5)
    ExpandGeneric,
    ExpandGenericSdf,
    // 2.5D (R5-4, `crate::perspective`)
    Flatten,
    StructurePerspective,
    CleanUp3D,
    // Shell leftovers and ChemDraw migration (R5-5, `crate::migrate`).
    ToolbarCurves,
    DocumentProperties,
    ImportStyleSheet,
    ImportTemplates,
    GettingStarted,
    Welcome,
    // Second view (R6-6, `crate::splitter`).
    Splitter,
    // R7-1: Text ▸ Stacked Below.
    StackedBelow,
    // R9-6: View ▸ 3D Preview (`crate::preview3d`).
    Preview3d,
    // R12-H2: biopolymer editing (`crate::biopoly`).
    MonomerPalette,
    BioCyclize,
    BioCrossLink,
    BioExpandResidues,
    BioContractResidues,
    BioCleanUp,
    BioTermini,
    BioResidueIds,
    BioColorByType,
    BioZigZag,
    BioBlocks,
    // R13-3: residues of the monomer library (`crate::residue_lib`).
    BioSwitchStereo,
    BioToggleStyle,
    BioReplaceMonomer,
    // R13-5: attachment points of two residues, Show Unlinked Branches.
    BioAttachments,
    BioUnlinkedBranches,
    // R13-4: the residue menu's commands (`crate::bio_display`).
    BioShowBonds,
    BioLinearPeptide,
    BioSelectBackbone,
    BioMergeSidechains,
    BioLineBreak,
    // R13-7: File ▸ Biomolecule Editor (`crate::bio_editor`).
    BiomoleculeEditor,
    // R14-4: Structure ▸ Biopolymer ▸ Monomer Manager (`crate::monomer_manager`).
    MonomerManager,
}

const fn k(ctrl: bool, shift: bool, alt: bool, key: Key) -> Option<(Modifiers, Key)> {
    Some((
        Modifiers {
            alt,
            ctrl: false,
            shift,
            mac_cmd: false,
            command: ctrl,
        },
        key,
    ))
}
const C: bool = true;
const N: bool = false;
type Row = (Cmd, Menu, &'static str, Option<(Modifiers, Key)>);
/// (command, menu, label, Windows accelerator)
pub const TABLE: &[Row] = {
    use Cmd::*;
    use Key as K;
    use Menu as M;
    &[
        (New, M::File, "New Document", k(C, N, N, K::N)),
        (Open, M::File, "Open…", k(C, N, N, K::O)),
        (Close, M::File, "Close", k(C, N, N, K::W)),
        (Save, M::File, "Save", k(C, N, N, K::S)),
        (SaveAs, M::File, "Save As…", k(C, C, N, K::S)),
        (PageSetup, M::File, "Page Setup…", k(C, C, N, K::P)),
        (Print, M::File, "Print…", k(C, N, N, K::P)),
        (Preferences, M::File, "Preferences…", None),
        (Exit, M::File, "Exit", None),
        (Undo, M::Edit, "Undo", k(C, N, N, K::Z)),
        (Redo, M::Edit, "Redo", k(C, C, N, K::Z)),
        (Repeat, M::Edit, "Repeat", k(C, N, N, K::Y)),
        (Cut, M::Edit, "Cut", k(C, N, N, K::X)),
        (Copy, M::Edit, "Copy", k(C, N, N, K::C)),
        (CopyCdxml, M::Edit, "CDXML Text", k(C, N, N, K::D)),
        (CopySmiles, M::Edit, "SMILES", k(C, N, C, K::C)),
        (
            CopyMolV3000,
            M::Edit,
            "Molfile V3000 Text",
            k(C, N, C, K::O),
        ),
        (CopyMolfile, M::Edit, "Molfile V2000 Text", k(C, C, C, K::O)),
        (CopyHelm, M::Edit, "HELM", k(C, N, C, K::E)),
        (CopyImage, M::Edit, "Image", None),
        (Paste, M::Edit, "Paste", k(C, N, N, K::V)),
        (PasteSmiles, M::Edit, "SMILES", k(C, N, C, K::P)),
        (PasteMol, M::Edit, "Molfile or CDXML Text", k(C, C, C, K::P)),
        (PasteHelm, M::Edit, "HELM", k(C, C, N, K::E)),
        (Clear, M::Edit, "Clear", k(N, N, N, K::Delete)),
        (SelectAll, M::Edit, "Select All", k(C, N, N, K::A)),
        (
            InvertSelection,
            M::Edit,
            "Invert Selection",
            k(C, C, N, K::I),
        ),
        (ActualSize, M::View, "Actual Size", k(N, N, N, K::F5)),
        (
            ShowDocument,
            M::View,
            "Show Whole Drawing",
            k(N, N, N, K::F6),
        ),
        (Magnify, M::View, "Magnify", k(N, N, N, K::F7)),
        (Reduce, M::View, "Reduce", k(N, N, N, K::F8)),
        (Rulers, M::View, "Rulers", k(N, N, N, K::F11)),
        (Crosshair, M::View, "Crosshair", k(C, N, N, K::H)),
        (Grid, M::View, "Grid", None),
        (InfoWindow, M::View, "Info Window", None),
        (PeriodicTable, M::View, "Periodic Table", k(C, C, N, K::T)),
        (ChemicalProperties, M::View, "Chemical Properties", None),
        (NmrWindow, M::View, "NMR Prediction", None),
        (AnalysisPanel, M::View, "Analysis Panel", None),
        (Palette, M::View, "Tool Palette", None),
        (AtomBar, M::View, "Atom Bar", None),
        (FixedLengths, M::Object, "Fixed Lengths", k(C, N, N, K::L)),
        (FixedAngles, M::Object, "Fixed Angles", k(C, N, N, K::E)),
        (Group, M::Object, "Group", k(C, N, N, K::G)),
        (Ungroup, M::Object, "Ungroup", k(C, C, N, K::G)),
        (IntegralGroup, M::Object, "Group Integral", None),
        (Join, M::Object, "Join", k(C, N, N, K::J)),
        (BringToFront, M::Object, "Bring to Front", k(N, N, N, K::F2)),
        (SendToBack, M::Object, "Send to Back", k(N, N, N, K::F3)),
        (
            Rotate180H,
            M::Object,
            "Rotate 180° Horizontal",
            k(C, C, N, K::H),
        ),
        (
            Rotate180V,
            M::Object,
            "Rotate 180° Vertical",
            k(C, C, N, K::V),
        ),
        (FlipH, M::Object, "Flip Horizontal", None),
        (FlipV, M::Object, "Flip Vertical", None),
        (Rotate, M::Object, "Rotate…", k(C, N, N, K::R)),
        (Scale, M::Object, "Scale…", k(C, N, N, K::K)),
        (AlignLeft, M::Object, "Left Edges", k(C, C, C, K::L)),
        (
            AlignHCenter,
            M::Object,
            "Left-Right Centers",
            k(C, C, C, K::C),
        ),
        (AlignRight, M::Object, "Right Edges", k(C, C, C, K::R)),
        (AlignTop, M::Object, "Top Edges", k(C, C, C, K::T)),
        (
            AlignVCenter,
            M::Object,
            "Top-Bottom Centers",
            k(C, C, C, K::M),
        ),
        (AlignBottom, M::Object, "Bottom Edges", k(C, C, C, K::B)),
        (DistributeH, M::Object, "Horizontally", k(C, C, C, K::H)),
        (DistributeV, M::Object, "Vertically", k(C, C, C, K::V)),
        (CenterOnPage, M::Object, "Center on Page", None),
        (
            CleanUpStructure,
            M::Structure,
            "Clean Up Structure",
            k(C, C, N, K::K),
        ),
        (
            CleanUpReaction,
            M::Structure,
            "Clean Up Reaction",
            k(C, C, N, K::X),
        ),
        (
            ToggleAromatic,
            M::Structure,
            "Toggle Aromatic Display",
            k(N, N, C, K::K),
        ),
        (
            ExpandHydrogens,
            M::Structure,
            "Show Explicit Hydrogens",
            None,
        ),
        (
            CollapseHydrogens,
            M::Structure,
            "Hide Explicit Hydrogens",
            None,
        ),
        (ShowStereo, M::Structure, "Show Stereochemistry", None),
        (
            NameToStructure,
            M::Structure,
            "Convert Name to Structure…",
            k(C, C, N, K::N),
        ),
        (
            StructureToName,
            M::Structure,
            "Convert Structure to Name",
            k(C, N, C, K::N),
        ),
        (FindSubstructure, M::Structure, "Find Substructure…", None),
        (InsertSequence, M::Structure, "Insert Sequence…", None),
        (CheckStructure, M::Structure, "Check Structure", None),
        (
            AddMultiCenterAttachment,
            M::Structure,
            "Add Multi-Center Attachment",
            None,
        ),
        (
            AddVariableAttachment,
            M::Structure,
            "Add Variable Attachment",
            None,
        ),
        (
            ToggleHydrogens,
            M::Structure,
            "Toggle Hydrogen Display",
            None,
        ),
        (ShowWarnings, M::View, "Show Chemical Warnings", None),
        (Plain, M::Text, "Plain", k(C, N, N, K::T)),
        (Bold, M::Text, "Bold", k(C, N, N, K::B)),
        (Italic, M::Text, "Italic", k(C, N, N, K::I)),
        (Underline, M::Text, "Underline", k(C, N, N, K::U)),
        (Formula, M::Text, "Formula", k(C, N, N, K::F)),
        (Subscript, M::Text, "Subscript", k(N, N, N, K::F9)),
        (Superscript, M::Text, "Superscript", k(N, N, N, K::F10)),
        (FlushLeft, M::Text, "Flush Left", k(C, C, N, K::L)),
        (Centered, M::Text, "Centered", k(C, C, N, K::C)),
        (FlushRight, M::Text, "Flush Right", k(C, C, N, K::R)),
        (Justified, M::Text, "Justified", k(C, C, N, K::J)),
        (StackedAbove, M::Text, "Stacked Above", None),
        (Automatic, M::Text, "Automatic", k(C, C, N, K::M)),
        (Font, M::Text, "Other Font…", None),
        (SizeOther, M::Text, "Other Size…", None),
        (LineSpacing, M::Text, "Line Spacing…", None),
        (InterpretChemically, M::Text, "Interpret Chemically", None),
        (CharacterMap, M::View, "Character Map", None),
        (ShowAtomId, M::Structure, "Show Atom ID", None),
        (CopyInchi, M::Edit, "InChI", None),
        (CopyInchiKey, M::Edit, "InChIKey", None),
        (PasteInchi, M::Edit, "InChI", None),
        (PasteFastaPeptide, M::Edit, "FASTA Peptide", None),
        (PasteFastaDna, M::Edit, "FASTA DNA", None),
        (PasteFastaRna, M::Edit, "FASTA RNA", None),
        (PasteBiopolymer, M::Edit, "Biopolymer Text (H-Ala-Gly-OH)", None),
        (CurvePlain, M::Curves, "Plain", None),
        (CurveDashed, M::Curves, "Dashed", None),
        (CurveBold, M::Curves, "Bold", None),
        (CurveFilled, M::Curves, "Filled", None),
        (ReverseArrow, M::Curves, "Reverse Arrow", None),
        (ColorByElement, M::Colors, "By Element", None),
        (ColorBlack, M::Colors, "Black", None),
        (ColorRed, M::Colors, "Red", None),
        (ColorBlue, M::Colors, "Blue", None),
        (ColorGreen, M::Colors, "Green", None),
        (ColorOrange, M::Colors, "Orange", None),
        (ColorPurple, M::Colors, "Purple", None),
        (ColorGray, M::Colors, "Gray", None),
        (Minimize, M::Window, "Minimize", k(C, N, N, K::M)),
        (Shortcuts, M::Help, "Keyboard Shortcuts", None),
        (About, M::Help, "About Bondpaper", None),
        (Revert, M::File, "Revert", None),
        (InsertFile, M::Edit, "Insert File…", None),
        (ListNicknames, M::File, "List Nicknames…", None),
        (AtomProperties, M::Structure, "Atom Properties…", None),
        (BondProperties, M::Structure, "Bond Properties…", None),
        (ExpandLabel, M::Structure, "Expand Label", None),
        (MonomerPalette, M::Structure, "Monomers…", None),
        (BioCyclize, M::Structure, "Cyclize Sequence", None),
        (BioCrossLink, M::Structure, "Add Cross-link", None),
        (BioExpandResidues, M::Structure, "Expand Residues", None),
        (BioContractResidues, M::Structure, "Contract Residues", None),
        (BioCleanUp, M::Structure, "Biopolymer Clean Up", None),
        (BioTermini, M::Structure, "Show Terminal Groups", None),
        (BioResidueIds, M::Structure, "Show Residue Numbers", None),
        (BioColorByType, M::Structure, "Color by Monomer Type", None),
        (BioZigZag, M::Structure, "Zig-zag Residues", None),
        (BioBlocks, M::Structure, "Number Residue Blocks", None),
        (BioSwitchStereo, M::Structure, "Switch Amino Acid Stereo", None),
        (BioToggleStyle, M::Structure, "One-Letter Amino Acid Codes", None),
        (BioReplaceMonomer, M::Structure, "Replace Current Monomer", None),
        (BioAttachments, M::Structure, "Attachment Points…", None),
        (BioUnlinkedBranches, M::Structure, "Show Unlinked Branches", None),
        (BioShowBonds, M::Structure, "Show Bonds", None),
        (BioLinearPeptide, M::Structure, "Linear Peptide", None),
        (BioSelectBackbone, M::Structure, "Select Biopolymer Backbone", None),
        (BioMergeSidechains, M::Structure, "Merge Side Chains With Residue", None),
        (BioLineBreak, M::Structure, "Insert Line Break", k(N, N, C, K::Enter)),
        (BiomoleculeEditor, M::File, "Biomolecule Editor…", None),
        (MonomerManager, M::Structure, "Monomer Manager…", None),
        (ContractLabel, M::Structure, "Contract Label…", None),
        (DefineNickname, M::Structure, "Define Nickname…", None),
        (HelpContents, M::Help, "Contents", k(N, N, N, K::F1)),
        (ToolbarGeneral, M::View, "General", None),
        (ToolbarStyle, M::View, "Style", None),
        (ToolbarObject, M::View, "Object", None),
        (ToolbarStructure, M::View, "Structure", None),
        (ZoomOther, M::View, "Other…", None),
        (CurveDoubled, M::Curves, "Doubled", None),
        (CurveClosed, M::Curves, "Closed", None),
        (CurveShaded, M::Curves, "Shaded", None),
        (CurveFaded, M::Curves, "Faded", None),
        (ArrowStartFull, M::Curves, "Full Arrow at Start", None),
        (ArrowEndFull, M::Curves, "Full Arrow at End", None),
        (HalfStartLeft, M::Curves, "Half Arrow at Start Left", None),
        (HalfStartRight, M::Curves, "Half Arrow at Start Right", None),
        (HalfEndLeft, M::Curves, "Half Arrow at End Left", None),
        (HalfEndRight, M::Curves, "Half Arrow at End Right", None),
        (ColorForeground, M::Colors, "Foreground", None),
        (ColorOther, M::Colors, "Other…", None),
        (HighlightBar, M::Colors, "Show Highlight Colors Toolbar", None),
        (RingFillBar, M::Colors, "Show Ring Fill Colors Toolbar", None),
        (AutonumberReaction, M::Structure, "Autonumber Reaction", None),
        (ClearReactionNumbers, M::Structure, "Clear Reaction Numbers", None),
        (MapReactionAtoms, M::Structure, "Map Reaction Atoms", None),
        (ClearReactionMap, M::Structure, "Clear Reaction Map", None),
        (
            ShowReactionInterpretation,
            M::View,
            "Show Reaction Interpretation",
            None,
        ),
        (AddToDictionary, M::Structure, "Add Structure to Dictionary…", None),
        (CopyHelmNatural, M::Edit, "HELM (Natural Analog)", None),
        (AnalyzeStoichiometry, M::Structure, "Analyze Stoichiometry", None),
        (ExpandGeneric, M::Structure, "Expand Generic Structure", None),
        (ExpandGenericSdf, M::Structure, "Expand Generic Structure to SDF…", None),
        (Flatten, M::Object, "Flatten", None),
        (StructurePerspective, M::Structure, "Structure Perspective", k(N, N, C, K::D)),
        (CleanUp3D, M::Structure, "3D Clean Up", k(C, C, N, K::D)),
        (ToolbarCurves, M::View, "Curves", None),
        (DocumentProperties, M::File, "Document Properties…", None),
        (ImportStyleSheet, M::File, "Import ChemDraw Style Sheet…", None),
        (ImportTemplates, M::File, "Import ChemDraw Templates…", None),
        (GettingStarted, M::Help, "Getting Started", None),
        (Welcome, M::Help, "Welcome Panel", None),
        (Splitter, M::View, "Add Splitter", k(C, C, C, K::S)),
        (StackedBelow, M::Text, "Stacked Below", None),
        (Preview3d, M::View, "3D Preview", None),
    ]
};
fn row(cmd: Cmd) -> &'static Row {
    TABLE
        .iter()
        .find(|r| r.0 == cmd)
        .expect("every command has a table row")
}
pub fn label(cmd: Cmd) -> &'static str {
    row(cmd).2
}
pub fn menu_of(cmd: Cmd) -> Menu {
    row(cmd).1
}
pub fn accel(cmd: Cmd) -> Option<KeyboardShortcut> {
    row(cmd).3.map(|(m, key)| KeyboardShortcut::new(m, key))
}
/// "Ctrl+Shift+Alt+K", in the order Windows menus print it.
pub fn shortcut_text(cmd: Cmd) -> Option<String> {
    let s = accel(cmd)?;
    let mut out = String::new();
    for (on, name) in [
        (s.modifiers.command, "Ctrl+"),
        (s.modifiers.shift, "Shift+"),
        (s.modifiers.alt, "Alt+"),
    ] {
        if on {
            out += name
        }
    }
    Some(out + s.logical_key.name())
}
/// Exact matching: Ctrl+Alt+O is not Ctrl+O.
pub fn lookup(m: Modifiers, key: Key) -> Option<Cmd> {
    let ctrl = m.command || m.ctrl || m.mac_cmd;
    TABLE.iter().find_map(|r| {
        let (s, k) = r.3?;
        (k == key && s.command == ctrl && s.shift == m.shift && s.alt == m.alt).then_some(r.0)
    })
}
/// Why a command cannot run in this build (shown on hover); `None` when it
/// can. Every command runs in this build: InChI and InChIKey come from the
/// built-in generator (`crate::inchi`, R4-1).
pub fn unavailable(_cmd: Cmd) -> Option<&'static str> {
    None
}
const COLORS: [(Cmd, [u8; 3]); 7] = [
    (Cmd::ColorBlack, [24, 36, 54]),
    (Cmd::ColorRed, [206, 52, 53]),
    (Cmd::ColorBlue, [26, 95, 205]),
    (Cmd::ColorGreen, [38, 140, 64]),
    (Cmd::ColorOrange, [230, 126, 34]),
    (Cmd::ColorPurple, [128, 62, 170]),
    (Cmd::ColorGray, [128, 134, 145]),
];
/// The Curves-menu style a command applies (WP-C).
fn curve_style(cmd: Cmd) -> Option<crate::curves::Style> {
    use crate::{curves::Style, figures::Tip};
    Some(match cmd {
        Cmd::CurveDoubled => Style::Doubled,
        Cmd::CurveClosed => Style::Closed,
        Cmd::CurveShaded => Style::Shaded,
        Cmd::CurveFaded => Style::Faded,
        Cmd::ArrowStartFull => Style::Tip(true, Tip::Full),
        Cmd::ArrowEndFull => Style::Tip(false, Tip::Full),
        Cmd::HalfStartLeft => Style::Tip(true, Tip::Left),
        Cmd::HalfStartRight => Style::Tip(true, Tip::Right),
        Cmd::HalfEndLeft => Style::Tip(false, Tip::Left),
        Cmd::HalfEndRight => Style::Tip(false, Tip::Right),
        _ => return None,
    })
}
const SUB: u8 = 32;
const SUP: u8 = 64;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LastAction {
    Cmd(Cmd),
    Rotate(f32),
    Scale(f32),
}
#[derive(Clone, Debug, PartialEq)]
pub enum Dialog {
    Rotate { degrees: f32, clockwise: bool },
    Scale { percent: f32 },
    PageSetup,
    About,
    /// View > Zoom > Other… (1–999 %).
    Zoom { percent: f32 },
    /// File > Revert confirmation.
    Revert,
    /// File > Print… (WP-G, crate::printing).
    Print,
    /// File > Document Settings… (WP-G, crate::docsettings).
    DocumentSettings,
}

/// Per-tab command state. Lives in `Editor::cmds`.
pub struct State {
    pub slot: u64,
    pub snapshot: bool,
    pub autosave_due: Option<Instant>,
    /// Name of the action in progress, consumed by `Editor::change`.
    pub action: Option<String>,
    pub undo_names: Vec<String>,
    pub redo_names: Vec<String>,
    pub last: Option<LastAction>,
    pub alt: bool,
    pub open_menu: Option<usize>,
    pub menu_buttons: Vec<(Id, Rect)>,
    pub dialog: Option<Dialog>,
    pub prefs_open: bool,
    pub prefs_page: crate::prefs::Page,
    pub context: Option<(Target, V)>,
    pub hint: Option<String>,
    pub tabs: Vec<String>,
    pub current_tab: usize,
    pub switch_tab: Option<usize>,
    /// A file to open in a tab (Recent Files, Open Samples); taken by the
    /// workspace after the frame.
    pub open_path: Option<std::path::PathBuf>,
    /// Size of the canvas in screen pixels, recorded each frame (zoom focus).
    pub view: V,
}
impl Default for State {
    fn default() -> Self {
        Self {
            slot: crate::prefs::new_slot(),
            snapshot: false,
            autosave_due: None,
            action: None,
            undo_names: vec![],
            redo_names: vec![],
            last: None,
            alt: false,
            open_menu: None,
            menu_buttons: vec![],
            dialog: None,
            prefs_open: false,
            prefs_page: Default::default(),
            context: None,
            hint: None,
            tabs: vec![],
            current_tab: 0,
            switch_tab: None,
            open_path: None,
            view: V::ZERO,
        }
    }
}

/// Undo name for a canvas edit made with a tool.
pub fn tool_action(t: Tool) -> &'static str {
    match t {
        Tool::Draw(_) => "Bond",
        Tool::Ring(..) => "Ring",
        Tool::Chain | Tool::Snake => "Chain",
        Tool::Cyclopentadiene | Tool::Chair(_) => "Ring",
        Tool::Atom(_) | Tool::Labeled(..) => "Atom Label",
        Tool::Charge(_) => "Charge",
        Tool::LonePair => "Lone Pair",
        Tool::Erase => "Erase",
        Tool::Select | Tool::Lasso => "Move",
        Tool::Text => "Text",
        Tool::Arrow => "Arrow",
        Tool::Figure(_) => "Shape",
        Tool::Bio(_) => "Bio Shape",
        Tool::Template => "Template",
        Tool::Number => "Numbering",
        Tool::Pan => "Change",
        Tool::Symbol(_) => "Chemical Symbol",
        Tool::Tlc => "TLC Plate",
        Tool::Gel => "Gel Plate",
        Tool::Perspective => "3D Rotate",
        Tool::Pen(_) => "Curve",
        Tool::AtomMap => "Reaction Map",
        Tool::Table => "Table",
        Tool::PeakAssign => "Assign Peak",
        Tool::Plasmid => "Plasmid Map",
        Tool::Integrate => "Integrate",
        Tool::Monomer => "Monomer",
        Tool::Baseline => "Baseline",
        Tool::Query(crate::enhanced::QueryTool::FreeSite) => "Free Sites",
        Tool::Query(crate::enhanced::QueryTool::AltGroup) => "Alternative Group",
        Tool::Query(_) => "Stereo Flag",
        Tool::MassFrag => "Mass Fragmentation",
        Tool::SynthCut(false) => "Synthesis",
        Tool::SynthCut(true) => "Retrosynthesis",
    }
}

/// MDL V3000 connection table, built from the validated V2000 writer.
pub fn mol_v3000(d: &Doc) -> crate::files::Result<String> {
    if d.arrows.is_empty() {
        crate::v3000::write(d)
    } else {
        crate::v3000::write_rxn(d)
    }
}

/// A single linear HELM polymer such as `PEPTIDE1{A.C.G}$$$$` or
/// `RNA1{R(A)P.R(U)}$$$$V2.0`. Paste Special ▸ HELM now reads full HELM
/// through `crate::helm` (R12-H1); this reader remains for its tests.
#[cfg(test)]
pub fn parse_helm(text: &str) -> crate::files::Result<(Vec<char>, crate::sequence::Kind)> {
    use crate::sequence::Kind;
    let t = text.trim();
    let body = t.split('$').next().unwrap_or("");
    if body.contains('|') {
        return Err("Only a single HELM polymer can be pasted".into());
    }
    let (head, rest) = body.split_once('{').ok_or("Not a HELM string")?;
    let inner = rest.strip_suffix('}').ok_or("Not a HELM string")?;
    let monomers: Vec<&str> = inner.split('.').filter(|m| !m.is_empty()).collect();
    if monomers.is_empty() {
        return Err("Empty HELM polymer".into());
    }
    if head.starts_with("PEPTIDE") {
        let seq = monomers
            .iter()
            .map(|m| {
                let c = m.chars().next().unwrap_or(' ');
                if m.chars().count() == 1 && crate::sequence::AMINO_ACIDS.iter().any(|a| a.0 == c) {
                    Ok(c)
                } else {
                    Err(format!("Unsupported HELM amino acid {m}"))
                }
            })
            .collect::<crate::files::Result<Vec<_>>>()?;
        return Ok((seq, Kind::Peptide));
    }
    if !head.starts_with("RNA") {
        return Err("Only PEPTIDE and RNA HELM polymers are supported".into());
    }
    let mut kind = None;
    let mut seq = vec![];
    for m in monomers {
        let (sugar, tail) = m.split_once('(').ok_or("Unsupported HELM nucleotide")?;
        let (b, _) = tail.split_once(')').ok_or("Unsupported HELM nucleotide")?;
        let this = match sugar {
            "R" => Kind::Rna,
            "[dR]" | "dR" => Kind::Dna,
            _ => return Err(format!("Unsupported HELM sugar {sugar}")),
        };
        if kind.is_some_and(|k| k != this) {
            return Err("Mixed DNA and RNA sugars are not supported".into());
        }
        kind = Some(this);
        let c = b.chars().next().filter(|_| b.chars().count() == 1);
        let allowed = if this == Kind::Rna { "ACGU" } else { "ACGT" };
        match c {
            Some(c) if allowed.contains(c) => seq.push(c),
            _ => return Err(format!("Unsupported HELM base {b}")),
        }
    }
    Ok((seq, kind.unwrap_or(Kind::Rna)))
}

fn clipboard_text() -> crate::files::Result<String> {
    arboard::Clipboard::new()
        .and_then(|mut c| c.get_text())
        .map_err(|e| format!("Clipboard: {e}"))
}

impl Editor {
    fn has_drawing(&self) -> bool {
        !(self.doc.atoms.is_empty()
            && self.doc.notes.is_empty()
            && self.doc.figures.is_empty()
            && self.doc.arrows.is_empty())
    }
    /// Selected objects as independent units: each connected group of
    /// selected atoms, and each caption, shape and arrow.
    pub fn objects(&self) -> Vec<(Selection, Rect)> {
        crate::transform::objects(self)
    }
    fn align(&mut self, cmd: Cmd) {
        use crate::transform::Edge;
        let edge = match cmd {
            Cmd::AlignLeft => Edge::Left,
            Cmd::AlignHCenter => Edge::HCenter,
            Cmd::AlignRight => Edge::Right,
            Cmd::AlignTop => Edge::Top,
            Cmd::AlignVCenter => Edge::VCenter,
            _ => Edge::Bottom,
        };
        crate::transform::align(self, edge)
    }
    fn distribute(&mut self, horizontal: bool) {
        crate::transform::distribute(self, horizontal)
    }
    fn restack_selection(&mut self, front: bool) {
        crate::transform::restack(self, front)
    }
    /// Mirrors the selection. With `keep_stereo` it is a 180° turn out of the
    /// plane, so wedges and hashed wedges swap and absolute stereo is kept.
    fn mirror(&mut self, vertical: bool, keep_stereo: bool) {
        let mut d = self.doc.clone();
        let ids = self.selection.normalized(&d);
        let (lo, hi) = ids.crop(&d).bounds();
        let c = (lo + hi) * 0.5;
        ids.map(&mut d, |p| {
            let v = p - c;
            c + if vertical {
                vec2(v.x, -v.y)
            } else {
                vec2(-v.x, v.y)
            }
        });
        for &i in &ids.arrows {
            d.arrows[i].3 *= -1.
        }
        // A mirror image swaps the sides of manually placed double-bond lines.
        for e in 0..d.bonds.len() {
            let (i, j) = (d.bonds[e].0, d.bonds[e].1);
            if ids.atoms.contains(&i) && ids.atoms.contains(&j) {
                use crate::model::DoublePos::*;
                let pos = d.meta(e).pos;
                if matches!(pos, Left | Right) {
                    d.set_double_pos(e, if pos == Left { Right } else { Left })
                }
            }
        }
        if !keep_stereo {
            crate::resave::mirrored(&mut d, &ids.atom_set(&self.doc));
        }
        if keep_stereo {
            crate::perspective::turn_over(&mut d, &ids.atom_set(&self.doc));
            for b in &mut d.bonds {
                if ids.atoms.contains(&b.0) && ids.atoms.contains(&b.1) {
                    b.2 = match b.2 {
                        4 | 15 | 16 => 5,
                        5 => 4,
                        k => k,
                    }
                }
            }
        }
        self.change(d)
    }
    pub fn rotate_selection(&mut self, angle: f32) {
        self.cmds.action = Some("Rotate".into());
        crate::transform::rotate_now(self, angle);
        self.cmds.last = Some(LastAction::Rotate(angle));
    }
    pub fn scale_selection(&mut self, f: f32) {
        let mut d = self.doc.clone();
        let ids = self.selection.clone();
        let (lo, hi) = ids.crop(&d).bounds();
        let c = (lo + hi) * 0.5;
        ids.map(&mut d, |p| c + (p - c) * f);
        crate::perspective::scale_z(&mut d, &ids.atom_set(&self.doc), f);
        for &i in &ids.arrows {
            d.arrows[i].3 *= f
        }
        self.cmds.action = Some("Scale".into());
        self.change(d);
        self.cmds.last = Some(LastAction::Scale(f));
    }
    fn center_on_page(&mut self) {
        let mut d = self.doc.clone();
        // Nothing selected centres the whole drawing, gels and TLC plates
        // included, so they keep their place next to the rest (R13-0).
        let ids = if self.selection.len() == 0 {
            Selection::everything(&d)
        } else {
            self.selection.clone()
        };
        let (lo, hi) = ids.crop(&d).bounds();
        let delta = crate::docstyle::page_rect(&d).center().to_vec2() - (lo + hi) * 0.5;
        ids.map(&mut d, |p| p + delta);
        self.change(d)
    }
    /// Merges selected atoms or fuses two selected bonds (transform.rs).
    pub fn join(&mut self) {
        crate::transform::join(self)
    }
    fn invert_selection(&mut self) {
        let all = Selection::everything(&self.doc);
        let s = &self.selection;
        let keep = |a: Vec<usize>, b: &[usize]| a.into_iter().filter(|i| !b.contains(i)).collect();
        self.selection = Selection {
            atoms: keep(all.atoms, &s.atoms),
            notes: keep(all.notes, &s.notes),
            figures: keep(all.figures, &s.figures),
            arrows: keep(all.arrows, &s.arrows),
            bonds: vec![],
            symbols: keep(all.symbols, &s.symbols),
            gels: keep(all.gels, &s.gels),
            plates: keep(all.plates, &s.plates),
        };
        self.tool = Tool::Select
    }
    fn edit_notes(&mut self, f: impl Fn(&mut Caption)) {
        let mut d = self.doc.clone();
        for &i in &self.selection.notes {
            f(&mut d.notes[i])
        }
        self.change(d)
    }
    pub fn set_note_faces(&mut self, f: impl Fn(&mut Face, char)) {
        self.edit_notes(|c| {
            let mut faces = c.faces();
            for (face, ch) in faces.iter_mut().zip(c.1.chars()) {
                f(face, ch)
            }
            c.set_faces(&faces)
        })
    }
    fn edit_figures(&mut self, f: impl Fn(&mut crate::figures::Pen, bool)) {
        let all_on = |get: fn(&crate::figures::Pen) -> bool| {
            self.selection
                .figures
                .iter()
                .all(|&i| get(&self.doc.figures[i].pen))
        };
        let on = match self.cmds.action.as_deref() {
            Some("Dashed") => all_on(|p| p.dashed),
            Some("Bold") => all_on(|p| p.width > 2.5),
            Some("Filled") => all_on(|p| p.filled),
            _ => false,
        };
        let mut d = self.doc.clone();
        for &i in &self.selection.figures {
            f(&mut d.figures[i].pen, on)
        }
        self.change(d)
    }
    fn export_doc(&self) -> Doc {
        if self.selection.len() == 0 {
            self.doc.clone()
        } else {
            self.selection.crop(&self.doc)
        }
    }
    /// Adds a drawing from outside the document beside the drawing: every
    /// object moves together and stays inside the coordinate limit (R5-6).
    pub fn insert_doc(&mut self, mut d: Doc) {
        let delta = crate::insert::placement(&self.doc, &d, crate::editor::PASTE_SHIFT);
        crate::insert::translate(&mut d, delta);
        // Colours join this document's palette (R4-8).
        let palette = crate::colormerge::merge(&self.doc, &mut d);
        let saved = std::mem::replace(&mut self.clip, d);
        self.paste();
        self.clip = saved;
        self.doc.palette = palette;
        self.fit = true
    }
    /// Text that Edit ▸ Copy As puts on the clipboard for `cmd`.
    pub fn copy_as_text(&self, cmd: Cmd) -> crate::files::Result<String> {
        let d = self.export_doc();
        match cmd {
            Cmd::CopyCdxml => Ok(d.cdxml()),
            Cmd::CopySmiles => d.smiles(),
            Cmd::CopyMolV3000 => mol_v3000(&d),
            Cmd::CopyHelm => crate::biopolymer::helm_text(&d),
            Cmd::CopyInchi => crate::inchi::inchi(&d),
            Cmd::CopyInchiKey => crate::inchi::inchi(&d).and_then(|s| crate::inchi::inchikey(&s)),
            Cmd::CopyHelmNatural => crate::biopolymer::helm_natural_analog(&d),
            _ if !d.arrows.is_empty() => d.to_rxn(),
            _ => crate::prefs::molfile(&d),
        }
    }
    fn copy_as(&mut self, cmd: Cmd, ctx: &Context) {
        let d = self.export_doc();
        let text = self.copy_as_text(cmd);
        match text {
            Err(e) if matches!(cmd, Cmd::CopyHelm | Cmd::CopyHelmNatural | Cmd::CopyInchi | Cmd::CopyInchiKey) => {
                self.status = e
            }
            Ok(t) => {
                ctx.copy_text(t);
                self.status = if cmd == Cmd::CopySmiles && !d.arrows.is_empty() {
                    "Copied reaction SMILES (SMIRKS)".into()
                } else {
                    format!("Copied {}", label(cmd))
                };
                if matches!(cmd, Cmd::CopyInchi | Cmd::CopyInchiKey) {
                    if let Some(note) = crate::inchi::unvalidated(&d, cmd == Cmd::CopyInchiKey) {
                        self.status += &format!(" · {note}")
                    }
                }
                if matches!(cmd, Cmd::CopyMolV3000 | Cmd::CopyMolfile) {
                    if let Some(note) = crate::exchange::mol_losses(&d) {
                        self.status += &format!(" · {note}")
                    }
                }
                if cmd == Cmd::CopyMolfile {
                    if let Some(note) = crate::attach::v2000_note(&d) {
                        self.status += &format!(" · {note}")
                    }
                }
            }
            Err(e) => self.error = Some(e),
        }
    }
    fn copy_image(&mut self, ctx: &Context) {
        match self.export_doc().raster(self.colors, 3, true) {
            Ok(b) => {
                ctx.copy_image(ColorImage::from_rgba_unmultiplied(
                    [b.width() as usize, b.height() as usize],
                    b.data(),
                ));
                self.status = "Copied image".into()
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Paste Special with the given clipboard text.
    pub fn paste_text(&mut self, cmd: Cmd, text: &str) -> crate::files::Result<()> {
        let t = text.trim();
        let d = match cmd {
            Cmd::PasteSmiles => Doc::from_smiles(crate::names::lookup(t).unwrap_or(t))?,
            // Full HELM 2.0 with the monomer library (R12-H1).
            // A peptide of library monomers pastes as a contracted residue
            // chain, as ChemDraw pastes it; Expand Residues gives the atoms
            // (R13-3). Residues keep their spacing, so no rescaling.
            Cmd::PasteHelm => match crate::residue_lib::paste(t, &self.doc)? {
                (d, true) => {
                    self.cmds.action = Some(format!("Paste {}", label(cmd)));
                    // Review 14: a BLOB alone said "Pasted 0 residues", and
                    // a BLOB on a chain was not mentioned.
                    let n = crate::biopoly::chains(&d).iter().map(|c| c.len()).sum::<usize>();
                    let blob = crate::blob::formula_note(&d).map(|b| format!("; {b}")).unwrap_or_default();
                    self.status = if n == 0 && !blob.is_empty() {
                        "Pasted".to_string()
                    } else {
                        format!("Pasted {n} residue{}; Expand Residues shows the atoms", if n == 1 { "" } else { "s" })
                    } + &crate::helm_extra::unknown_note(&d)
                        + &blob;
                    self.insert_doc(d);
                    return Ok(());
                }
                (d, false) => d,
            },
            Cmd::PasteFastaPeptide => crate::biopolymer::from_fasta(t, crate::sequence::Kind::Peptide)?,
            Cmd::PasteFastaDna => crate::biopolymer::from_fasta(t, crate::sequence::Kind::Dna)?,
            Cmd::PasteFastaRna => crate::biopolymer::from_fasta(t, crate::sequence::Kind::Rna)?,
            Cmd::PasteBiopolymer => crate::biopolymer::from_text(t)?,
            Cmd::PasteInchi => crate::inchi::parse(t)?,
            _ => {
                let structural = ["<CDXML", "<cml", "<molecule", "$RXN", "M  END", "V2000", "V3000"]
                    .iter()
                    .any(|k| t.contains(k));
                match crate::clipboard::decode_text(text)? {
                    crate::clipboard::Decoded::Drawing(d) if structural => *d,
                    _ => return Err("Expected molfile, RXN, CML or CDXML text".into()),
                }
            }
        };
        self.cmds.action = Some(format!("Paste {}", label(cmd)));
        self.insert_external(d);
        Ok(())
    }
    /// File name used by the &f header/footer code.
    pub fn file_label(&self) -> String {
        self.path
            .as_ref()
            .or(self.source.as_ref())
            .and_then(|p| p.file_name())
            .map_or_else(|| "Untitled".into(), |n| n.to_string_lossy().into_owned())
    }
    /// File > Document Settings… (WP-G); for the File menu (WP-D).
    pub fn open_document_settings(&mut self) {
        self.cmds.dialog = Some(Dialog::DocumentSettings)
    }

    pub fn enabled(&self, cmd: Cmd) -> bool {
        use Cmd::*;
        if unavailable(cmd).is_some() {
            return false;
        }
        let s = &self.selection;
        let objects = || self.objects().len();
        match cmd {
            Undo => !self.undo.is_empty(),
            Redo => !self.redo.is_empty(),
            Repeat => self.cmds.last.is_some(),
            Cut | Clear => s.len() > 0,
            Copy | CopyImage => self.has_drawing(),
            CopyCdxml | CopySmiles | CopyMolV3000 | CopyMolfile | CopyHelm | CopyHelmNatural
            | StructureToName | CopyInchi | CopyInchiKey | AddToDictionary => !self.doc.atoms.is_empty(),
            ExpandGeneric | ExpandGenericSdf => !self.doc.atoms.is_empty() && self.query_search.expand.job.is_none(),
            // The system clipboard may hold a structure from another program.
            Paste => true,
            SelectAll | InvertSelection | Print | ShowDocument => self.has_drawing(),
            Join => s.atoms.len() >= 2 || (s.atoms.is_empty() && s.bonds.len() == 2),
            BringToFront | SendToBack => s.len() > 0,
            Group | IntegralGroup => objects() >= 2,
            Ungroup => self.selection_grouped(),
            Rotate180H | Rotate180V | FlipH | FlipV | Rotate | Scale => s.len() > 0,
            Flatten => crate::perspective::has_depth(&self.doc),
            CleanUp3D => !self.doc.bonds.is_empty(),
            AlignLeft | AlignHCenter | AlignRight | AlignTop | AlignVCenter | AlignBottom => {
                s.len() > 1 && objects() >= 2
            }
            DistributeH | DistributeV => s.len() > 2 && objects() >= 3,
            CenterOnPage => self.has_drawing(),
            CleanUpStructure | ExpandHydrogens | CollapseHydrogens | ToggleAromatic
            | CheckStructure | ToggleHydrogens => !self.doc.atoms.is_empty(),
            CleanUpReaction => crate::reaction_layout::has_reaction(&self.doc),
            AnalyzeStoichiometry => crate::stoich::can_analyze(&self.doc),
            AddMultiCenterAttachment | AddVariableAttachment => self.can_attach(),
            Formula | Justified | LineSpacing => !s.notes.is_empty(),
            Plain | Bold | Italic | Underline | Subscript | Superscript | FlushLeft | Centered
            | FlushRight | StackedAbove | StackedBelow | Automatic | Font | SizeOther | InterpretChemically => {
                self.text_targets()
            }
            ShowAtomId => !self.doc.atoms.is_empty(),
            CurvePlain | CurveDashed | CurveBold | CurveFilled | CurveDoubled | CurveClosed
            | CurveShaded | CurveFaded => !s.figures.is_empty(),
            ArrowStartFull | ArrowEndFull | HalfStartLeft | HalfStartRight | HalfEndLeft
            | HalfEndRight => !(s.figures.is_empty() && s.arrows.is_empty()),
            ReverseArrow => !s.arrows.is_empty(),
            ColorBlack | ColorRed | ColorBlue | ColorGreen | ColorOrange | ColorPurple
            | ColorGray | ColorForeground | ColorOther => s.len() > 0 || !s.arrows.is_empty(),
            ColorByElement => !self.doc.atoms.is_empty(),
            Revert => self.can_revert(),
            AtomProperties => self.property_atom().is_some(),
            BondProperties => self.property_bond().is_some(),
            ExpandLabel => (0..self.doc.atoms.len()).any(|i| crate::labels::is_label(&self.doc, i)),
            ContractLabel => s.atoms.len() > 1,
            DefineNickname => !s.atoms.is_empty(),
            AutonumberReaction | MapReactionAtoms => {
                !self.doc.atoms.is_empty() && crate::reaction_map::step_count(&self.doc) > 0
            }
            ClearReactionNumbers => self.doc.has_reaction_numbers(),
            ClearReactionMap => self.doc.atoms.iter().any(|a| a.map != 0),
            // Biopolymer commands need a sequence in the drawing (R12-H2).
            BioCyclize | BioExpandResidues | BioCleanUp | BioTermini | BioResidueIds | BioColorByType | BioZigZag
            | BioBlocks => !crate::biopoly::chains(&self.doc).is_empty(),
            BioCrossLink | BioAttachments => self.selection.atoms.iter().filter(|&&i| crate::biopoly::is_residue(&self.doc, i)).count() == 2,
            BioUnlinkedBranches => !crate::biopoly::chains(&self.doc).is_empty(),
            BioShowBonds => !crate::biopoly::chains(&self.doc).is_empty(),
            BioLinearPeptide | BioSelectBackbone => crate::bio_display::has_target(self),
            BioMergeSidechains => crate::bio_display::can_merge(self),
            BioLineBreak => crate::bio_display::can_break(self),
            BioContractResidues => !self.doc.atoms.is_empty(),
            BioSwitchStereo | BioToggleStyle => {
                crate::biopoly::chains(&self.doc).iter().any(|c| c.kind == crate::monomers::PolymerType::Peptide)
            }
            BioReplaceMonomer => {
                self.bio.label().is_some()
                    && (self.selection.atoms.iter().any(|&i| crate::biopoly::is_residue(&self.doc, i))
                        || self.bio.cursor.get().is_some_and(|i| crate::biopoly::is_residue(&self.doc, i)))
            }
            _ => true,
        }
    }
    pub fn checked(&self, cmd: Cmd) -> Option<bool> {
        use Cmd::*;
        let p = crate::prefs::get();
        Some(match cmd {
            Rulers => crate::docstyle::prefs().rulers,
            Crosshair => p.crosshair,
            Grid => self.grid,
            InfoWindow => p.info_window,
            Palette => p.show_palette,
            AtomBar => p.show_atom_bar,
            AnalysisPanel => self.analysis_open,
            NmrWindow => self.nmr.open,
            // Sequence display settings (R12-H2).
            MonomerPalette => self.bio.open,
            BioTermini => self.doc.display.bio.termini,
            // Per residue when residues are picked (R16-3).
            BioResidueIds => crate::residue_display::ids_checked(self),
            BioColorByType => self.doc.display.bio.color_by_type,
            BioZigZag => self.doc.display.bio.zigzag,
            BioBlocks => crate::bio_display::block_mode(&self.doc.display.bio),
            BioShowBonds => self.doc.display.bio.bonds,
            BioLinearPeptide => self.bio_linear_on(),
            BioToggleStyle => crate::residue_display::style_checked(self),
            BioUnlinkedBranches => self.doc.display.bio.unlinked_branches,
            FixedLengths => self.bond_tools.fixed_lengths,
            FixedAngles => self.bond_tools.fixed_angles,
            ShowStereo => self.stereo.show,
            StructurePerspective => self.doc.depth_cue,
            ShowReactionInterpretation => self.rxn_view.show,
            ShowWarnings => p.show_warnings,
            ColorBlack | ColorRed | ColorBlue | ColorGreen | ColorOrange | ColorPurple
            | ColorGray | ColorForeground
                if self.selection.len() > 0 || !self.selection.arrows.is_empty() =>
            {
                let rgb = if cmd == ColorForeground {
                    self.doc.style.ink
                } else {
                    COLORS.iter().find(|c| c.0 == cmd).map_or([0; 3], |c| c.1)
                };
                crate::colors::in_use(&self.doc, &self.selection).contains(&rgb)
            }
            CurveDoubled | CurveClosed | CurveShaded | CurveFaded | ArrowStartFull
            | ArrowEndFull | HalfStartLeft | HalfStartRight | HalfEndLeft | HalfEndRight => {
                crate::curves::all_on(&self.doc, &self.selection, curve_style(cmd)?)
            }
            HighlightBar => self.color_ui.highlight_bar,
            RingFillBar => self.color_ui.ring_bar,
            Shortcuts => self.help,
            ToolbarGeneral | ToolbarStyle | ToolbarObject | ToolbarStructure | ToolbarCurves => {
                crate::toolbars::Toolbar::of(cmd).is_some_and(|t| t.shown(&p))
            }
            Welcome => self.r55.welcome,
            Preview3d => self.preview3d.open,
            CharacterMap => self.text_tools.charmap.open,
            InterpretChemically => {
                self.selection.notes.iter().all(|&i| self.doc.notes[i].2.interpret)
                    && self
                        .text_label_targets()
                        .iter()
                        .all(|&i| !self.doc.atoms[i].label_fmt.plain)
            }
            _ => return None,
        })
    }
    /// Menu text, with the action name for Undo and Redo.
    pub fn menu_text(&self, cmd: Cmd) -> String {
        match cmd {
            Cmd::Undo => match self.cmds.undo_names.last() {
                Some(n) if !self.undo.is_empty() => format!("Undo {n}"),
                _ => "Undo".into(),
            },
            Cmd::Redo => match self.cmds.redo_names.last() {
                Some(n) if !self.redo.is_empty() => format!("Redo {n}"),
                _ => "Redo".into(),
            },
            Cmd::Splitter if self.split.on => "Remove Splitter".into(),
            _ => label(cmd).into(),
        }
    }
    /// Runs a command. Returns false when it is unavailable.
    pub fn exec(&mut self, cmd: Cmd, ctx: &Context) -> bool {
        use Cmd::*;
        if !self.enabled(cmd) {
            self.status = format!("{} is not available here", label(cmd));
            return false;
        }
        self.cmds.action = Some(match menu_of(cmd) {
            Menu::Text => format!("Text {}", label(cmd)),
            Menu::Colors => "Color".into(),
            Menu::Object if label(cmd).ends_with("Edges") || label(cmd).ends_with("Centers") => {
                "Align".into()
            }
            Menu::Object if cmd == DistributeH || cmd == DistributeV => "Distribute".into(),
            _ => label(cmd).trim_end_matches('…').into(),
        });
        let mut repeatable = false;
        match cmd {
            New => self.request("New", ctx),
            Open => self.request("Open", ctx),
            Close => self.request("Close", ctx),
            // Open/Save preferences: save format, Prompt for Comment (R4-3).
            Save => self.save_document(false),
            SaveAs => self.save_document(true),
            PageSetup => self.cmds.dialog = Some(Dialog::PageSetup),
            Print => self.cmds.dialog = Some(Dialog::Print),
            Preferences => self.cmds.prefs_open = true,
            Exit => ctx.send_viewport_cmd(ViewportCommand::Close),
            Undo => self.history(true),
            Redo => self.history(false),
            Repeat => {
                self.cmds.action = None;
                match self.cmds.last {
                    Some(LastAction::Cmd(c)) => {
                        self.exec(c, ctx);
                    }
                    Some(LastAction::Rotate(a)) if self.selection.len() > 0 => {
                        self.rotate_selection(a)
                    }
                    Some(LastAction::Scale(f)) if self.selection.len() > 0 => {
                        self.scale_selection(f)
                    }
                    _ => self.status = "Select objects to repeat the last action".into(),
                }
            }
            Cut => {
                self.copy_to_system();
                self.delete()
            }
            Copy => {
                self.copy_to_system();
                self.check_after_copy()
            }
            CopyCdxml | CopySmiles | CopyMolV3000 | CopyMolfile | CopyHelm | CopyHelmNatural | CopyInchi
            | CopyInchiKey => self.copy_as(cmd, ctx),
            CopyImage => self.copy_image(ctx),
            Paste => self.paste_from_system(),
            PasteSmiles | PasteMol | PasteHelm | PasteFastaPeptide | PasteFastaDna
            | PasteFastaRna | PasteBiopolymer | PasteInchi => {
                if let Err(e) = clipboard_text().and_then(|t| self.paste_text(cmd, &t)) {
                    self.error = Some(e)
                }
            }
            Clear => self.delete(),
            SelectAll => self.select_all(),
            InvertSelection => self.invert_selection(),
            ActualSize => self.zoom = 1.,
            ShowDocument => self.fit = true,
            Magnify => self.zoom_by(crate::zoom::STEP),
            Reduce => self.zoom_by(1. / crate::zoom::STEP),
            Rulers => crate::docstyle::set_rulers(!crate::docstyle::prefs().rulers),
            Crosshair => crate::prefs::set(|p| p.crosshair = !p.crosshair),
            Grid => self.grid = !self.grid,
            InfoWindow => crate::prefs::set(|p| p.info_window = !p.info_window),
            PeriodicTable => self.open_table(),
            ChemicalProperties => crate::chemprops::toggle(ctx),
            NmrWindow => self.nmr.open = !self.nmr.open,
            AnalysisPanel => {
                self.analysis_open = !self.analysis_open;
                self.fit = self.has_drawing()
            }
            Palette => crate::prefs::set(|p| p.show_palette = !p.show_palette),
            AtomBar => crate::prefs::set(|p| p.show_atom_bar = !p.show_atom_bar),
            FixedLengths => {
                self.toggle_fixed_lengths();
                let on = self.bond_tools.fixed_lengths;
                crate::prefs::set(|p| p.fixed_lengths = on);
            }
            FixedAngles => self.toggle_fixed_angles(),
            Join => {
                self.join();
                repeatable = true
            }
            BringToFront | SendToBack => {
                self.restack_selection(cmd == BringToFront);
                repeatable = true
            }
            Rotate180H | Rotate180V | FlipH | FlipV => {
                self.mirror(
                    matches!(cmd, Rotate180V | FlipV),
                    matches!(cmd, Rotate180H | Rotate180V),
                );
                repeatable = true
            }
            Rotate => {
                self.cmds.dialog = Some(Dialog::Rotate {
                    degrees: 15.,
                    clockwise: false,
                })
            }
            Scale => self.cmds.dialog = Some(Dialog::Scale { percent: 100. }),
            AlignLeft | AlignHCenter | AlignRight | AlignTop | AlignVCenter | AlignBottom => {
                self.align(cmd);
                repeatable = true
            }
            DistributeH | DistributeV => {
                self.distribute(cmd == DistributeH);
                repeatable = true
            }
            CenterOnPage => self.center_on_page(),
            CleanUpStructure => {
                let mut d = self.doc.clone();
                match d.cleanup(&self.selection.atoms) {
                    Ok(()) => {
                        // Clean Up Structure lays out in 2D: depth goes (R5-4).
                        crate::perspective::flatten(&mut d, &self.selection.atoms);
                        self.change(d)
                    }
                    Err(e) => self.error = Some(e),
                }
                repeatable = true
            }
            CleanUpReaction => {
                self.cleanup_reaction();
                repeatable = true
            }
            CheckStructure => {
                self.check_structure();
            }
            AutonumberReaction => {
                self.autonumber_reaction();
                repeatable = true
            }
            ClearReactionNumbers => {
                self.clear_reaction_numbers();
            }
            MapReactionAtoms => {
                self.map_reaction_atoms();
                repeatable = true
            }
            ClearReactionMap => {
                self.clear_reaction_map();
            }
            ShowReactionInterpretation => self.rxn_view.show = !self.rxn_view.show,
            AddMultiCenterAttachment => {
                self.add_attachment(crate::attach::AttachKind::Multi);
            }
            AddVariableAttachment => {
                self.add_attachment(crate::attach::AttachKind::Variable);
            }
            ToggleHydrogens => self.toggle_hydrogens(),
            ShowWarnings => crate::prefs::set(|p| p.show_warnings = !p.show_warnings),
            ExpandHydrogens => self.hydrogen_action(true),
            CollapseHydrogens => self.hydrogen_action(false),
            // Selection-aware (WP-I): per-object indicators or the view toggle.
            ShowStereo => self.toggle_show_stereo(),
            NameToStructure => self.smiles_input = Some(String::new()),
            AddToDictionary => self.open_add_to_dictionary(),
            AnalyzeStoichiometry => self.analyze_stoichiometry(),
            ExpandGeneric => self.expand_generic(),
            ExpandGenericSdf => self.expand_generic_sdf(),
            Flatten => self.flatten_selection(),
            StructurePerspective => self.toggle_perspective(),
            CleanUp3D => {
                self.clean_up_3d();
                repeatable = true
            }
            StructureToName => {
                let d = self.export_doc();
                self.structure_to_name(&d)
            }
            FindSubstructure => self.query_search.open = true,
            InsertSequence => self.sequence.open = true,
            Plain | Bold | Italic | Underline | Subscript | Superscript => {
                // Captions and atom labels together (WP-B textfmt).
                self.exec_text(cmd);
                repeatable = true
            }
            Formula => {
                self.set_note_faces(|f, c| {
                    f.flags = (f.flags & !(SUB | SUP))
                        | if c.is_ascii_digit() {
                            SUB
                        } else if matches!(c, '+' | '-' | '−') {
                            SUP
                        } else {
                            0
                        }
                });
                repeatable = true
            }
            FlushLeft | Centered | FlushRight | Justified | StackedAbove | StackedBelow | Automatic
            | InterpretChemically => {
                self.exec_text(cmd);
                repeatable = true
            }
            Font | SizeOther | LineSpacing | CharacterMap | ShowAtomId => {
                self.exec_text(cmd);
            }
            CurvePlain => self.edit_figures(|p, _| {
                p.dashed = false;
                p.filled = false;
                p.doubled = false;
                p.shade = crate::figures::Shade::Flat;
                p.width = crate::figures::Pen::default().width
            }),
            CurveDoubled | CurveClosed | CurveShaded | CurveFaded | ArrowStartFull
            | ArrowEndFull | HalfStartLeft | HalfStartRight | HalfEndLeft | HalfEndRight => {
                if let Some(style) = curve_style(cmd) {
                    self.curve_style(style)
                }
                repeatable = true
            }
            ColorForeground => {
                self.apply_color(None);
                repeatable = true
            }
            ColorOther => {
                let used = crate::colors::in_use(&self.doc, &self.selection);
                let start = used.first().copied().unwrap_or(self.doc.style.ink);
                self.color_ui.other = Some((crate::colors::Target::Color, start))
            }
            HighlightBar => self.color_ui.highlight_bar = !self.color_ui.highlight_bar,
            RingFillBar => self.color_ui.ring_bar = !self.color_ui.ring_bar,
            CurveDashed => self.edit_figures(|p, on| p.dashed = !on),
            CurveBold => self.edit_figures(|p, on| {
                p.width = if on {
                    crate::figures::Pen::default().width
                } else {
                    crate::figures::Pen::default().width * 2.
                }
            }),
            CurveFilled => self.edit_figures(|p, on| {
                p.filled = !on;
                p.shade = crate::figures::Shade::Flat
            }),
            ReverseArrow => {
                let mut d = self.doc.clone();
                for &i in &self.selection.arrows {
                    d.arrows[i].reverse()
                }
                self.change(d)
            }
            ColorByElement => self.color_by_element(),
            ColorBlack | ColorRed | ColorBlue | ColorGreen | ColorOrange | ColorPurple
            | ColorGray => {
                let rgb = COLORS.iter().find(|c| c.0 == cmd).map(|c| c.1).unwrap();
                self.apply_color(Some(rgb));
                repeatable = true
            }
            Minimize => ctx.send_viewport_cmd(ViewportCommand::Minimized(true)),
            Shortcuts => self.help = !self.help,
            About => self.cmds.dialog = Some(Dialog::About),
            HelpContents => self.help_contents(ctx),
            Revert => self.cmds.dialog = Some(Dialog::Revert),
            InsertFile => self.insert_file_dialog(),
            ListNicknames => self.choose_nickname(true),
            AtomProperties => {
                if let Some(i) = self.property_atom() {
                    if !self.selection.atoms.contains(&i) {
                        self.selection = Default::default();
                        self.selection.atoms = vec![i]
                    }
                    self.keys.props = Some(crate::hotkeys::PropTarget::Atom(i))
                }
            }
            BondProperties => {
                if let Some(i) = self.property_bond() {
                    self.keys.props = Some(crate::hotkeys::PropTarget::Bond(i))
                }
            }
            ExpandLabel => {
                self.cmds.action = Some("Expand Label".into());
                self.expand_labels()
            }
            ContractLabel => self.labels.contract = Some(String::new()),
            DefineNickname => self.labels.define = Some((String::new(), None)),
            ToolbarGeneral | ToolbarStyle | ToolbarObject | ToolbarStructure | ToolbarCurves => {
                if let Some(t) = crate::toolbars::Toolbar::of(cmd) {
                    crate::prefs::set(|p| t.toggle(p))
                }
            }
            // R5-5 (`crate::migrate`, `crate::docprops`, `crate::welcome`).
            DocumentProperties => self.open_doc_properties(None),
            ImportStyleSheet => self.import_style_sheet_dialog(),
            ImportTemplates => self.import_templates_dialog(),
            GettingStarted => self.getting_started(ctx),
            Welcome => self.r55.welcome = !self.r55.welcome,
            Splitter => crate::splitter::toggle(self),
            // Biopolymer editing (R12-H2, `crate::biopoly`).
            MonomerPalette => {
                self.bio.open = !self.bio.open;
                if self.bio.open {
                    self.tool = Tool::Monomer
                }
            }
            BioCyclize => self.bio_cyclize(),
            BioCrossLink => self.bio_cross_link(),
            BioExpandResidues => self.bio_expand(),
            BioContractResidues => self.bio_contract(),
            BioCleanUp => self.bio_clean_up(),
            BioTermini => self.bio_toggle(crate::biopoly::Setting::Termini),
            BioResidueIds => self.bio_residue_ids(),
            BioColorByType => self.bio_toggle(crate::biopoly::Setting::Colors),
            BioZigZag => self.bio_toggle(crate::biopoly::Setting::ZigZag),
            BioBlocks => self.bio_toggle(crate::biopoly::Setting::Blocks),
            BioSwitchStereo => self.bio_switch_stereo(),
            BioToggleStyle => self.bio_toggle_style(),
            BioReplaceMonomer => self.bio_replace(),
            BioAttachments => self.bio_attachments(),
            BioUnlinkedBranches => self.bio_toggle(crate::biopoly::Setting::Unlinked),
            BioShowBonds => self.bio_show_bonds(),
            BioLinearPeptide => self.bio_linear(),
            BioSelectBackbone => self.bio_select_backbone(),
            BioMergeSidechains => self.bio_merge(),
            BioLineBreak => self.bio_line_break(),
            BiomoleculeEditor => self.bio_editor_open(),
            MonomerManager => self.monomer_manager_open(),
            Preview3d => self.preview3d.open = !self.preview3d.open,
            ZoomOther => {
                self.cmds.dialog = Some(Dialog::Zoom {
                    percent: (self.zoom * 100.).round(),
                })
            }
            Group | IntegralGroup => self.group_selection(cmd == IntegralGroup),
            Ungroup => self.ungroup_selection(),
            ToggleAromatic => self.toggle_aromatic(),
        }
        if repeatable {
            self.cmds.last = Some(LastAction::Cmd(cmd))
        }
        self.cmds.action = None;
        true
    }
    /// Keyboard accelerators. Returns true when the key press was consumed.
    pub fn dispatch(&mut self, c: &Context) -> bool {
        self.cmds.alt = c.input(|i| i.modifiers.alt);
        let presses: Vec<(Modifiers, Key)> = c.input(|i| {
            i.events
                .iter()
                .filter_map(|e| match e {
                    Event::Key {
                        key,
                        pressed: true,
                        modifiers,
                        ..
                    } => Some((*modifiers, *key)),
                    // The platform turns Ctrl+C/X/V with any extra modifiers into
                    // clipboard events; recover the chord from the held modifiers.
                    Event::Copy => Some((i.modifiers, Key::C)),
                    Event::Cut => Some((i.modifiers, Key::X)),
                    Event::Paste(_) => Some((i.modifiers, Key::V)),
                    _ => None,
                })
                .collect()
        });
        let mut handled = false;
        for (m, key) in presses {
            let ctrl = m.command || m.ctrl;
            let plain = !ctrl && !m.alt && !m.shift;
            let cmd = if plain && key == Key::Home {
                Some(Cmd::ShowDocument)
            } else {
                lookup(m, key)
            };
            if let Some(cmd) = cmd {
                if self.enabled(cmd) {
                    self.exec(cmd, c);
                    handled = true
                } else if !plain {
                    self.status = format!("{} is not available here", label(cmd));
                    handled = true
                }
            } else if m.alt && !ctrl && !m.shift {
                if let Some(i) = Menu::ALL.iter().position(|menu| menu.mnemonic().0 == key) {
                    self.cmds.open_menu = Some(i)
                }
                handled = true
            } else if ctrl || m.alt {
                // Exact matching: unbound modifier chords never fall through
                // to tool keys or hotkeys.
                handled = true
            }
        }
        handled
    }

    // ------------------------------------------------------------ menus

    pub fn item(&mut self, ui: &mut Ui, ctx: &Context, cmd: Cmd) {
        let mut text = self.menu_text(cmd);
        if let Some(on) = self.checked(cmd) {
            text = format!("{} {text}", if on { "✔" } else { "   " })
        }
        let mut b = Button::new(text);
        // Exit is closed by the window manager's Alt+F4, not by a table row.
        let shortcut = if cmd == Cmd::Exit {
            Some("Alt+F4".to_string())
        } else {
            shortcut_text(cmd)
        };
        if let Some(s) = shortcut {
            b = b.shortcut_text(s)
        }
        let r = ui.add_enabled(self.enabled(cmd), b);
        crate::menu_fit::record_cmd(ui, cmd, r.rect);
        let r = if let Some(why) = unavailable(cmd) {
            r.on_disabled_hover_text(why)
        } else {
            r
        };
        if r.clicked() {
            ui.close_menu();
            self.exec(cmd, ctx);
        }
    }
    fn title(menu: Menu, ui: &Ui, alt: bool) -> WidgetText {
        let (_, at) = menu.mnemonic();
        let color = ui.visuals().text_color();
        let font = TextStyle::Button.resolve(ui.style());
        let mut job = text::LayoutJob::default();
        for (i, ch) in menu.title().chars().enumerate() {
            let mut f = TextFormat::simple(font.clone(), color);
            if alt && i == at {
                f.underline = Stroke::new(1., color)
            }
            job.append(&ch.to_string(), 0., f)
        }
        job.into()
    }
    /// The menu bar with zoom controls on the right.
    pub fn menu_bar(&mut self, ui: &mut Ui, ctx: &Context) {
        egui::menu::bar(ui, |ui| {
            let bar = ui.id();
            if let Some(i) = self.cmds.open_menu.take() {
                if let Some(&(id, rect)) = self.cmds.menu_buttons.get(i) {
                    let mut st = egui::menu::BarState::load(ctx, bar);
                    let root: &mut Option<egui::menu::MenuRoot> = &mut st;
                    *root = Some(egui::menu::MenuRoot::new(rect.left_bottom(), id));
                    st.store(ctx, bar);
                }
            }
            let alt = ui.input(|i| i.modifiers.alt);
            let mut buttons = vec![];
            for menu in Menu::ALL {
                let title = Self::title(menu, ui, alt);
                let r = ui.menu_button(title, |ui| self.menu_contents(ui, ctx, menu));
                buttons.push((r.response.id, r.response.rect));
            }
            self.cmds.menu_buttons = buttons;
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if ui
                    .button("Fit")
                    .on_hover_text("Show whole drawing [F6]")
                    .clicked()
                {
                    self.exec(Cmd::ShowDocument, ctx);
                }
                if ui.button("+").on_hover_text("Magnify [F7]").clicked() {
                    self.exec(Cmd::Magnify, ctx);
                }
                self.zoom_combo(ui, ctx);
                if ui.button("−").on_hover_text("Reduce [F8]").clicked() {
                    self.exec(Cmd::Reduce, ctx);
                }
            });
        });
    }
    /// Menu contents come from the table-driven layout in `crate::menus`.
    fn menu_contents(&mut self, ui: &mut Ui, ctx: &Context, menu: Menu) {
        ui.set_min_width(230.);
        let items = crate::menus::menu_layout(self, menu);
        crate::menu_fit::enter(menu.title());
        crate::menu_fit::body(ui, false, |ui| self.show_items(ui, ctx, &items));
        crate::menu_fit::leave();
    }
    /// Colors menu body (WP-C); also for the context menus (WP-D).
    pub fn colors_submenu(&mut self, ui: &mut Ui, ctx: &Context) {
        use Cmd::*;
        ui.horizontal(|ui| {
            crate::colors::swatch(ui, self.doc.style.ink);
            self.item(ui, ctx, ColorForeground);
        });
        ui.separator();
        for (cmd, rgb) in COLORS {
            ui.horizontal(|ui| {
                crate::colors::swatch(ui, rgb);
                self.item(ui, ctx, cmd);
            });
        }
        self.palette_menu(ui);
        ui.separator();
        self.item(ui, ctx, ColorByElement);
        ui.separator();
        self.item(ui, ctx, HighlightBar);
        self.item(ui, ctx, RingFillBar);
    }
    /// Object > Add Frame (WP-C adds the two shadowed rectangles).
    pub fn add_frame_menu(&mut self, ui: &mut Ui) {
        for (k, shadow, name) in crate::menus::FRAMES {
            if ui.button(name).clicked() {
                self.cmds.action = Some("Add Frame".into());
                self.add_frame(k, shadow);
                ui.close_menu()
            }
        }
    }
    pub fn arrow_style_menu(&mut self, ui: &mut Ui) {
        for kind in crate::arrows::Kind::ALL {
            if ui
                .selectable_label(self.arrow_kind == kind, kind.name())
                .clicked()
            {
                self.arrow_kind = kind;
                if !self.selection.arrows.is_empty() {
                    let mut d = self.doc.clone();
                    for &i in &self.selection.arrows {
                        d.arrows[i].set_kind(kind)
                    }
                    self.cmds.action = Some("Arrow Style".into());
                    self.change(d)
                }
                ui.close_menu()
            }
        }
    }

    // ------------------------------------------------------------ windows

    /// View > Info Window: pointer, drag and selection geometry in points.
    pub fn info_ui(&mut self, ctx: &Context) {
        if !crate::prefs::get().info_window {
            return;
        }
        let k = self.doc.style.scale;
        let mut open = true;
        Window::new("Info")
            .open(&mut open)
            .resizable(false)
            .collapsible(true)
            .default_pos(ctx.screen_rect().right_top() + vec2(-220., 90.))
            .show(ctx, |ui| {
                Grid::new("info").num_columns(2).show(ui, |ui| {
                    let mut row = |a: &str, b: String| {
                        ui.label(a);
                        ui.monospace(b);
                        ui.end_row();
                    };
                    match self.hotspot {
                        Some(p) => {
                            row("X", format!("{:.1} pt", p.x * k));
                            row("Y", format!("{:.1} pt", -p.y * k));
                            if let Some(s) = self.start {
                                let v = p - s;
                                row("dX", format!("{:.1} pt", v.x * k));
                                row("dY", format!("{:.1} pt", -v.y * k));
                                row("Distance", format!("{:.1} pt", v.length() * k));
                                row("Angle", format!("{:.1}°", (-v.y).atan2(v.x).to_degrees()));
                            }
                            match crate::editor::hit_zoom(&self.doc, p, self.zoom) {
                                crate::editor::Hit::Edge(i) => {
                                    let b = &self.doc.bonds[i];
                                    let v = self.doc.atoms[b.1].p - self.doc.atoms[b.0].p;
                                    row("Bond length", format!("{:.2} pt", v.length() * k));
                                    row(
                                        "Bond angle",
                                        format!("{:.1}°", (-v.y).atan2(v.x).to_degrees()),
                                    );
                                }
                                crate::editor::Hit::Node(i) => {
                                    let a = &self.doc.atoms[i];
                                    row("Atom", format!("{} #{}", a.e, i + 1));
                                }
                                _ => {}
                            }
                        }
                        None => row("Pointer", "outside the drawing".into()),
                    }
                    if self.selection.len() > 0 {
                        let (lo, hi) = self.selection.crop(&self.doc).bounds();
                        row("Selection X", format!("{:.1} pt", lo.x * k));
                        row("Selection Y", format!("{:.1} pt", -hi.y * k));
                        row("Width", format!("{:.1} pt", (hi.x - lo.x) * k));
                        row("Height", format!("{:.1} pt", (hi.y - lo.y) * k));
                    }
                    if let Some(Dialog::Scale { percent }) = &self.cmds.dialog {
                        row("Scale", format!("{percent:.0}%"));
                    }
                });
            });
        if !open {
            crate::prefs::set(|p| p.info_window = false)
        }
    }
    /// View > Crosshair: full-height guides through the pointer.
    pub fn crosshair_ui(&self, ctx: &Context) {
        if !crate::prefs::get().crosshair {
            return;
        }
        let Some((r, _, _)) = crate::docstyle::canvas_view(ctx) else {
            return;
        };
        let Some(pos) = ctx.pointer_hover_pos().filter(|p| r.contains(*p)) else {
            return;
        };
        let painter = ctx.layer_painter(LayerId::background()).with_clip_rect(r);
        let stroke = Stroke::new(1., Color32::from_rgba_unmultiplied(26, 95, 205, 120));
        painter.line_segment([pos2(r.left(), pos.y), pos2(r.right(), pos.y)], stroke);
        painter.line_segment([pos2(pos.x, r.top()), pos2(pos.x, r.bottom())], stroke);
    }
    pub fn dialog_open(&self) -> bool {
        self.cmds.dialog.is_some() || self.text_tools.dialog_open() || self.r55.modal()
    }
    pub fn dialogs_ui(&mut self, ctx: &Context) {
        let Some(mut dialog) = self.cmds.dialog.clone() else {
            return;
        };
        let mut close = false;
        let mut apply = false;
        Modal::new(Id::new("command_dialog")).show(ctx, |ui| {
            match &mut dialog {
                Dialog::Rotate { degrees, clockwise } => {
                    ui.heading("Rotate");
                    ui.add(
                        DragValue::new(degrees)
                            .range(-360.0..=360.)
                            .suffix("°")
                            .speed(0.5),
                    );
                    ui.horizontal(|ui| {
                        ui.radio_value(clockwise, false, "Counterclockwise");
                        ui.radio_value(clockwise, true, "Clockwise");
                    });
                    crate::gestures::rotate_options(ui, &mut self.frame);
                }
                Dialog::Scale { percent } => {
                    ui.heading("Scale");
                    ui.add(DragValue::new(percent).range(1.0..=1000.).suffix(" %"));
                    crate::transform::scale_options(ui, &mut self.frame, self.doc.bond_length());
                }
                Dialog::PageSetup => crate::print::page_setup_ui(ui, &self.doc),
                Dialog::Print => {
                    crate::printing::dialog_ui(ui, &self.doc, self.selection.len() > 0)
                }
                Dialog::DocumentSettings => crate::docsettings::dialog_ui(ui, &self.doc),
                Dialog::About => {
                    ui.heading("Bondpaper");
                    ui.label("A chemical drawing editor.");
                    ui.small(format!("Version {}", env!("CARGO_PKG_VERSION")));
                }
                Dialog::Zoom { percent } => {
                    ui.heading("Zoom");
                    ui.add(
                        DragValue::new(percent)
                            .range(crate::zoom::MIN_PERCENT..=crate::zoom::MAX_PERCENT)
                            .suffix(" %"),
                    );
                }
                Dialog::Revert => {
                    ui.heading(format!("Revert {}?", self.filename()));
                    ui.label("All changes since the last save will be lost.");
                }
            }
            ui.horizontal(|ui| {
                if matches!(dialog, Dialog::About) {
                    close = ui.button("Close").clicked();
                } else {
                    apply |= ui.button("OK").clicked();
                    close =
                        ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape));
                }
            });
        });
        if apply {
            close = true;
            match &dialog {
                Dialog::Rotate { degrees, clockwise } => {
                    let a = degrees.to_radians();
                    crate::gestures::rotate_from_dialog(self, if *clockwise { a } else { -a })
                }
                Dialog::Scale { percent } => {
                    self.scale_selection(crate::transform::scale_factor(self, *percent))
                }
                Dialog::PageSetup => {
                    if let Some(d) = crate::print::page_setup_apply(ctx, &self.doc) {
                        self.cmds.action = Some("Page Setup".into());
                        self.change(d)
                    }
                }
                Dialog::About => {}
                Dialog::Print => {
                    if let Err(e) = crate::printing::dialog_apply(self, ctx) {
                        self.error = Some(e)
                    }
                }
                Dialog::DocumentSettings => {
                    if let Some(d) = crate::docsettings::dialog_apply(ctx, &self.doc) {
                        self.cmds.action = Some("Document Settings".into());
                        self.change(d)
                    }
                }
                Dialog::Zoom { percent } => self.set_zoom_percent(*percent),
                Dialog::Revert => {
                    if let Err(e) = self.revert() {
                        self.error = Some(e)
                    }
                }
            }
        }
        if close && !apply && matches!(dialog, Dialog::PageSetup) {
            crate::print::page_setup_cancel(ctx)
        }
        if close && !apply && matches!(dialog, Dialog::Print) {
            crate::printing::dialog_cancel(ctx)
        }
        if close && !apply && matches!(dialog, Dialog::DocumentSettings) {
            crate::docsettings::dialog_cancel(ctx)
        }
        self.cmds.dialog = if close { None } else { Some(dialog) };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::captions::Justify;
    use crate::model::L;
    const BOLD: u8 = 1;

    /// Hotkey inventory section 5, Windows bindings.
    const EXPECTED: &[(Cmd, &str)] = &[
        (Cmd::New, "Ctrl+N"),
        (Cmd::Open, "Ctrl+O"),
        (Cmd::Save, "Ctrl+S"),
        (Cmd::SaveAs, "Ctrl+Shift+S"),
        (Cmd::Print, "Ctrl+P"),
        (Cmd::PageSetup, "Ctrl+Shift+P"),
        (Cmd::Close, "Ctrl+W"),
        (Cmd::Undo, "Ctrl+Z"),
        (Cmd::Redo, "Ctrl+Shift+Z"),
        (Cmd::Repeat, "Ctrl+Y"),
        (Cmd::Cut, "Ctrl+X"),
        (Cmd::Copy, "Ctrl+C"),
        (Cmd::Paste, "Ctrl+V"),
        (Cmd::Clear, "Delete"),
        (Cmd::SelectAll, "Ctrl+A"),
        (Cmd::InvertSelection, "Ctrl+Shift+I"),
        (Cmd::CopyCdxml, "Ctrl+D"),
        (Cmd::CopySmiles, "Ctrl+Alt+C"),
        (Cmd::CopyMolV3000, "Ctrl+Alt+O"),
        (Cmd::CopyMolfile, "Ctrl+Shift+Alt+O"),
        (Cmd::CopyHelm, "Ctrl+Alt+E"),
        (Cmd::PasteSmiles, "Ctrl+Alt+P"),
        (Cmd::PasteMol, "Ctrl+Shift+Alt+P"),
        (Cmd::PasteHelm, "Ctrl+Shift+E"),
        (Cmd::ActualSize, "F5"),
        (Cmd::ShowDocument, "F6"),
        (Cmd::Magnify, "F7"),
        (Cmd::Reduce, "F8"),
        (Cmd::Rulers, "F11"),
        (Cmd::Crosshair, "Ctrl+H"),
        (Cmd::Minimize, "Ctrl+M"),
        (Cmd::HelpContents, "F1"),
        (Cmd::FixedLengths, "Ctrl+L"),
        (Cmd::FixedAngles, "Ctrl+E"),
        (Cmd::Group, "Ctrl+G"),
        (Cmd::Ungroup, "Ctrl+Shift+G"),
        (Cmd::Join, "Ctrl+J"),
        (Cmd::BringToFront, "F2"),
        (Cmd::SendToBack, "F3"),
        (Cmd::Rotate180H, "Ctrl+Shift+H"),
        // 2.5D (R5-4).
        (Cmd::StructurePerspective, "Alt+D"),
        (Cmd::CleanUp3D, "Ctrl+Shift+D"),
        (Cmd::Splitter, "Ctrl+Shift+Alt+S"),
        (Cmd::Rotate180V, "Ctrl+Shift+V"),
        (Cmd::Rotate, "Ctrl+R"),
        (Cmd::Scale, "Ctrl+K"),
        (Cmd::AlignLeft, "Ctrl+Shift+Alt+L"),
        (Cmd::AlignHCenter, "Ctrl+Shift+Alt+C"),
        (Cmd::AlignRight, "Ctrl+Shift+Alt+R"),
        (Cmd::AlignTop, "Ctrl+Shift+Alt+T"),
        (Cmd::AlignVCenter, "Ctrl+Shift+Alt+M"),
        (Cmd::AlignBottom, "Ctrl+Shift+Alt+B"),
        (Cmd::DistributeH, "Ctrl+Shift+Alt+H"),
        (Cmd::DistributeV, "Ctrl+Shift+Alt+V"),
        (Cmd::CleanUpStructure, "Ctrl+Shift+K"),
        (Cmd::CleanUpReaction, "Ctrl+Shift+X"),
        (Cmd::ToggleAromatic, "Alt+K"),
        // R13-4: a line break in a sequence (ChemDraw's Alt+Enter).
        (Cmd::BioLineBreak, "Alt+Enter"),
        (Cmd::NameToStructure, "Ctrl+Shift+N"),
        (Cmd::StructureToName, "Ctrl+Alt+N"),
        (Cmd::FlushLeft, "Ctrl+Shift+L"),
        (Cmd::Centered, "Ctrl+Shift+C"),
        (Cmd::FlushRight, "Ctrl+Shift+R"),
        (Cmd::Justified, "Ctrl+Shift+J"),
        (Cmd::Automatic, "Ctrl+Shift+M"),
        (Cmd::Plain, "Ctrl+T"),
        (Cmd::Bold, "Ctrl+B"),
        (Cmd::Italic, "Ctrl+I"),
        (Cmd::Underline, "Ctrl+U"),
        (Cmd::Formula, "Ctrl+F"),
        (Cmd::Subscript, "F9"),
        (Cmd::Superscript, "F10"),
        (Cmd::PeriodicTable, "Ctrl+Shift+T"),
    ];
    fn parse(s: &str) -> (Modifiers, Key) {
        let parts: Vec<&str> = s.split('+').collect();
        let (last, mods) = parts.split_last().unwrap();
        let m = Modifiers {
            alt: mods.contains(&"Alt"),
            ctrl: mods.contains(&"Ctrl"),
            shift: mods.contains(&"Shift"),
            mac_cmd: false,
            command: mods.contains(&"Ctrl"),
        };
        (m, Key::from_name(last).unwrap())
    }
    #[test]
    fn accelerator_table_matches_chemdraw() {
        for (i, a) in TABLE.iter().enumerate() {
            for b in &TABLE[i + 1..] {
                assert!(a.0 != b.0, "duplicate command {:?}", a.0);
                if let (Some(x), Some(y)) = (a.3, b.3) {
                    assert!(x != y, "{:?} and {:?} share a shortcut", a.0, b.0);
                }
            }
        }
        for &(cmd, text) in EXPECTED {
            assert_eq!(shortcut_text(cmd).as_deref(), Some(text), "{cmd:?}");
            let (m, key) = parse(text);
            assert_eq!(lookup(m, key), Some(cmd), "{text}");
            assert_eq!(
                accel(cmd),
                Some(KeyboardShortcut::new(Modifiers { ctrl: false, ..m }, key))
            );
        }
        // Every bound command is in the expected list (no stray bindings).
        for r in TABLE.iter().filter(|r| r.3.is_some()) {
            assert!(EXPECTED.iter().any(|e| e.0 == r.0), "{:?} unexpected", r.0);
        }
        // Exact matching.
        assert_eq!(
            lookup(parse("Ctrl+Alt+O").0, Key::O),
            Some(Cmd::CopyMolV3000)
        );
        assert_eq!(lookup(parse("Ctrl+Shift+Alt+Q").0, Key::Q), None);
        assert_eq!(lookup(Modifiers::NONE, Key::O), None);
    }

    fn press(e: &mut Editor, ctx: &Context, chord: &str) -> bool {
        let (m, key) = parse(chord);
        press_events(
            e,
            ctx,
            m,
            vec![Event::Key {
                key,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: m,
            }],
        )
    }
    fn press_events(e: &mut Editor, ctx: &Context, m: Modifiers, events: Vec<Event>) -> bool {
        let mut handled = false;
        let input = RawInput {
            events,
            modifiers: m,
            ..Default::default()
        };
        let _ = ctx.run(input, |c| handled = e.dispatch(c));
        handled
    }
    fn chain() -> Editor {
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        e.doc.add(vec2(48., 0.), "C");
        e.doc.add(vec2(72., 40.), "O");
        e.doc.link(0, 1, 1);
        e.doc.link(1, 2, 1);
        e
    }
    #[test]
    fn modifier_chords_match_exactly() {
        let ctx = Context::default();
        let mut e = chain();
        assert!(press(&mut e, &ctx, "Ctrl+Alt+O"));
        assert_eq!(e.command, None, "Ctrl+Alt+O must not open a file");
        assert!(!e.periodic.open);
        assert_eq!(
            lookup(parse("Ctrl+Alt+P").0, Key::P),
            Some(Cmd::PasteSmiles)
        );
        assert!(press(&mut e, &ctx, "Ctrl+O"));
        assert_eq!(e.command, Some("Open"));
        e.command = None;
        assert!(press(&mut e, &ctx, "Ctrl+Shift+T"));
        assert!(e.periodic.open);
        // Ctrl+D copies CDXML instead of duplicating.
        let atoms = e.doc.atoms.len();
        e.select_all();
        let out = {
            let (m, key) = parse("Ctrl+D");
            let input = RawInput {
                events: vec![Event::Key {
                    key,
                    physical_key: None,
                    pressed: true,
                    repeat: false,
                    modifiers: m,
                }],
                modifiers: m,
                ..Default::default()
            };
            ctx.run(input, |c| {
                e.dispatch(c);
            })
        };
        assert_eq!(e.doc.atoms.len(), atoms);
        assert!(out
            .platform_output
            .commands
            .iter()
            .any(|c| matches!(c, OutputCommand::CopyText(t) if t.contains("<CDXML"))));
        // Ctrl+Y repeats instead of redoing.
        let mut d = e.doc.clone();
        d.atoms[0].q = 1;
        e.change(d);
        e.history(true);
        let before = e.doc.clone();
        assert!(press(&mut e, &ctx, "Ctrl+Y"));
        assert_eq!(e.doc, before);
        assert_eq!(e.redo.len(), 1);
        // Unbound chords are swallowed so they never switch tools.
        e.tool = Tool::Draw(1);
        assert!(press(&mut e, &ctx, "Ctrl+Shift+Q"));
        assert!(e.tool == Tool::Draw(1));
        // Alt+letter opens a menu.
        assert!(press(&mut e, &ctx, "Alt+E"));
        assert_eq!(e.cmds.open_menu, Some(1));
        // Delete without a selection falls through to the hotkey layer.
        e.selection = Default::default();
        assert!(!press(&mut e, &ctx, "Delete"));
        e.select_all();
        assert!(press(&mut e, &ctx, "Delete"));
        assert!(e.doc.atoms.is_empty());
    }
    #[test]
    fn clipboard_chords_keep_their_modifiers() {
        let ctx = Context::default();
        let mut e = chain();
        let m = parse("Ctrl+Alt+C").0;
        let out = {
            let input = RawInput {
                events: vec![Event::Copy],
                modifiers: m,
                ..Default::default()
            };
            ctx.run(input, |c| {
                e.dispatch(c);
            })
        };
        assert!(out
            .platform_output
            .commands
            .iter()
            .any(|c| matches!(c, OutputCommand::CopyText(t) if t == "CCO")));
        // Ctrl+Shift+C centers the selected caption instead of copying.
        e.doc
            .notes
            .push(Caption::plain(vec2(0., 80.), "Note".into()));
        e.selection = Selection {
            notes: vec![0],
            ..Default::default()
        };
        assert!(press_events(
            &mut e,
            &ctx,
            parse("Ctrl+Shift+C").0,
            vec![Event::Copy]
        ));
        assert_eq!(e.doc.notes[0].2.align, Justify::Center);
    }
    #[test]
    fn undo_names_the_action() {
        let ctx = Context::default();
        let mut e = chain();
        assert_eq!(e.menu_text(Cmd::Undo), "Undo");
        e.doc.add(vec2(200., 90.), "N");
        e.select_all();
        e.exec(Cmd::FlipH, &ctx);
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Flip Horizontal");
        e.exec(Cmd::AlignTop, &ctx);
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Align");
        e.exec(Cmd::Undo, &ctx);
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Flip Horizontal");
        assert_eq!(e.menu_text(Cmd::Redo), "Redo Align");
        e.tool = Tool::Ring(6, true);
        let (d, _) = e.gesture(e.tool, vec2(300., 0.), vec2(300., 0.), false);
        e.change(d);
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Ring");
        assert_eq!(e.menu_text(Cmd::Redo), "Redo");
    }
    #[test]
    fn align_and_distribute_objects() {
        let ctx = Context::default();
        let mut e = Editor::default();
        for (x, y) in [(0., 0.), (100., 37.), (400., -20.)] {
            let a = e.doc.add(vec2(x, y), "C");
            let b = e.doc.add(vec2(x + 40., y + 10.), "C");
            e.doc.link(a, b, 1);
        }
        e.select_all();
        assert_eq!(e.objects().len(), 3);
        assert!(e.exec(Cmd::AlignTop, &ctx));
        let tops: Vec<f32> = (0..3).map(|i| e.doc.atoms[2 * i].p.y).collect();
        assert!(tops.iter().all(|&y| (y + 20.).abs() < 1e-4), "{tops:?}");
        // Bonds keep their shape.
        assert_eq!(e.doc.atoms[3].p - e.doc.atoms[2].p, vec2(40., 10.));
        assert!(e.exec(Cmd::DistributeH, &ctx));
        let c: Vec<f32> = (0..3).map(|i| e.doc.atoms[2 * i].p.x + 20.).collect();
        assert!(((c[1] - c[0]) - (c[2] - c[1])).abs() < 1e-3, "{c:?}");
        assert!(e.exec(Cmd::AlignLeft, &ctx));
        assert!((0..3).all(|i| e.doc.atoms[2 * i].p.x.abs() < 1e-4));
        // Two objects cannot be distributed.
        e.selection.atoms.truncate(4);
        assert!(!e.enabled(Cmd::DistributeV));
    }
    #[test]
    fn rotate_180_keeps_stereo_but_flip_inverts() {
        let ctx = Context::default();
        let mut e = chain();
        e.doc.bonds[0].2 = 4;
        e.select_all();
        e.exec(Cmd::Rotate180H, &ctx);
        assert_eq!(e.doc.bonds[0].2, 5);
        assert_eq!(e.doc.atoms[0].p.x, 72.);
        e.exec(Cmd::Repeat, &ctx);
        assert_eq!(e.doc.bonds[0].2, 4);
        assert_eq!(e.doc.atoms[0].p.x, 0.);
        e.exec(Cmd::FlipV, &ctx);
        assert_eq!(e.doc.bonds[0].2, 4);
        assert_eq!(e.doc.atoms[2].p.y, 0.);
        e.rotate_selection(std::f32::consts::FRAC_PI_2);
        let before = e.doc.clone();
        e.exec(Cmd::Repeat, &ctx);
        assert_ne!(e.doc, before);
        e.scale_selection(2.);
        let len = (e.doc.atoms[1].p - e.doc.atoms[0].p).length();
        assert!((len - 96.).abs() < 1e-3);
    }
    #[test]
    fn join_and_invert() {
        let ctx = Context::default();
        let mut e = chain();
        let o = e.doc.add(vec2(200., 0.), "N");
        let p = e.doc.add(vec2(248., 0.), "C");
        e.doc.link(o, p, 1);
        e.selection.atoms = vec![2, o];
        e.exec(Cmd::InvertSelection, &ctx);
        assert_eq!(e.selection.atoms, vec![0, 1, 4]);
        e.selection.atoms = vec![2, o];
        assert!(e.exec(Cmd::Join, &ctx));
        assert_eq!(e.doc.atoms.len(), 4);
        assert_eq!(e.doc.bonds.len(), 3);
        // The N fragment moved onto O and its other atom is bonded to O.
        let last = e.doc.atoms.len() - 1;
        assert!(e.doc.find(2, last).is_some());
        assert_eq!(e.doc.atoms[last].p, vec2(72. + 48., 40.));
    }
    #[test]
    fn stacking_text_and_colors() {
        let ctx = Context::default();
        let mut e = Editor::default();
        e.doc
            .notes
            .push(Caption::plain(vec2(0., 0.), "CH3CO2H".into()));
        e.doc.notes.push(Caption::plain(vec2(0., 50.), "B".into()));
        e.selection.notes = vec![0];
        e.exec(Cmd::BringToFront, &ctx);
        assert_eq!(e.doc.notes[1].1, "CH3CO2H");
        assert_eq!(e.selection.notes, vec![1]);
        e.exec(Cmd::Bold, &ctx);
        assert!(e.doc.notes[1].faces().iter().all(|f| f.flags & BOLD != 0));
        e.exec(Cmd::Bold, &ctx);
        assert!(e.doc.notes[1].faces().iter().all(|f| f.flags & BOLD == 0));
        e.exec(Cmd::Formula, &ctx);
        let f = e.doc.notes[1].faces();
        assert_eq!(f[2].flags, SUB);
        assert_eq!(f[0].flags, 0);
        e.exec(Cmd::ColorRed, &ctx);
        assert!(e.doc.notes[1]
            .faces()
            .iter()
            .all(|f| f.color == Some([206, 52, 53])));
        e.exec(Cmd::SendToBack, &ctx);
        assert_eq!(e.doc.notes[0].1, "CH3CO2H");
    }
    #[test]
    fn copy_formats() {
        let e = chain();
        let v3 = mol_v3000(&e.doc).unwrap();
        assert!(v3.contains("V3000"));
        assert!(v3.contains("M  V30 COUNTS 3 2 0 0 0"));
        assert!(v3.contains("M  V30 3 O "));
        assert!(v3.contains("M  V30 2 1 2 3"));
        let mut d = e.doc.clone();
        d.atoms[2].q = -1;
        d.bonds[0].2 = 4;
        let v3 = mol_v3000(&d).unwrap();
        assert!(v3.contains("CHG=-1"), "{v3}");
        assert!(v3.contains("M  V30 1 1 1 2 CFG=1"), "{v3}");
        assert!(v3.ends_with("M  END\n"));
    }
    #[test]
    fn helm_and_paste_special() {
        use crate::sequence::Kind;
        assert_eq!(
            parse_helm("PEPTIDE1{A.G.C}$$$$").unwrap(),
            (vec!['A', 'G', 'C'], Kind::Peptide)
        );
        assert_eq!(
            parse_helm("RNA1{R(A)P.R(U)}$$$$V2.0").unwrap(),
            (vec!['A', 'U'], Kind::Rna)
        );
        assert_eq!(
            parse_helm(&crate::sequence::helm(&['G', 'T'], Kind::Dna)).unwrap(),
            (vec!['G', 'T'], Kind::Dna)
        );
        assert!(parse_helm("PEPTIDE1{A}|PEPTIDE2{G}$$$$").is_err());
        let mut e = chain();
        e.paste_text(Cmd::PasteSmiles, "c1ccccc1").unwrap();
        assert_eq!(e.doc.atoms.len(), 9);
        assert!(e.doc.atoms[3..].iter().all(|a| a.p.x > 72.));
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Paste SMILES");
        let mol = e.doc.subset(&[0, 1, 2]).to_mol().unwrap();
        e.paste_text(Cmd::PasteMol, &mol).unwrap();
        assert_eq!(e.doc.atoms.len(), 12);
        // A peptide pastes as residues (R13-3): Gly and its two termini.
        e.paste_text(Cmd::PasteHelm, "PEPTIDE1{G}$$$$").unwrap();
        assert_eq!(e.doc.atoms.len(), 15);
    }
    #[test]
    fn mirror_swaps_manual_double_bond_side() {
        // Integration of WP6 Flip with WP1 double-bond positions.
        let mut e = chain();
        e.doc.bonds[0].2 = 2;
        e.doc.set_double_pos(0, crate::model::DoublePos::Left);
        e.selection.atoms = vec![0, 1, 2];
        e.mirror(true, false);
        assert_eq!(e.doc.meta(0).pos, crate::model::DoublePos::Right);
    }
    #[test]
    fn fixed_lengths_and_angles() {
        // Bond-end geometry lives in WP1's `Editor::bond_end` (15° steps, the
        // drawing's bond length); these commands toggle its two constraints.
        let ctx = Context::default();
        let mut e = Editor::default();
        let (a, q) = (V::ZERO, vec2(100., 3.));
        let snapped = e.bond_end(&e.doc, a, q, false);
        assert!((snapped.length() - L).abs() < 1e-3);
        assert!(snapped.y.abs() < 1e-3);
        assert_eq!(e.bond_end(&e.doc, a, q, true), q);
        let on = e.bond_tools.fixed_lengths;
        e.exec(Cmd::FixedLengths, &ctx);
        assert_eq!(e.bond_tools.fixed_lengths, !on);
        assert_eq!(e.checked(Cmd::FixedLengths), Some(!on));
        let (d, _) = e.gesture(Tool::Draw(1), V::ZERO, vec2(100., 0.), false);
        assert!((d.atoms[1].p.x - 100.).abs() < 1e-3);
        e.exec(Cmd::FixedLengths, &ctx);
        let (d, _) = e.gesture(Tool::Draw(1), V::ZERO, vec2(100., 0.), false);
        assert!((d.atoms[1].p.x - L).abs() < 1e-3);
        let angles = e.bond_tools.fixed_angles;
        e.exec(Cmd::FixedAngles, &ctx);
        assert_eq!(e.bond_tools.fixed_angles, !angles);
        let free_angle = e.bond_end(&e.doc, a, q, false);
        assert!((free_angle.length() - L).abs() < 1e-3);
        assert!((free_angle.angle() - q.angle()).abs() < 1e-4);
    }
    #[test]
    fn view_commands_and_names() {
        let ctx = Context::default();
        let mut e = chain();
        e.zoom = 0.5;
        e.exec(Cmd::ActualSize, &ctx);
        assert_eq!(e.zoom, 1.);
        e.exec(Cmd::Magnify, &ctx);
        assert!(e.zoom > 1.);
        e.exec(Cmd::Reduce, &ctx);
        assert!((e.zoom - 1.).abs() < 1e-5);
        e.exec(Cmd::ShowDocument, &ctx);
        assert!(e.fit);
        e.exec(Cmd::StructureToName, &ctx);
        assert_eq!(e.doc.notes.last().map(|n| n.1.as_str()), Some("ethanol"));
        // Grouping needs two or more objects (WP4 provides it).
        e.selection = Default::default();
        assert!(!e.enabled(Cmd::Group));
        assert!(!e.exec(Cmd::Group, &ctx));
    }
}
