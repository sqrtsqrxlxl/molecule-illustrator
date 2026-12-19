//! Table-driven menu layout (WP-D). The menu bar and every context menu are
//! built as a tree of [`Item`]s and drawn by [`Editor::show_items`], so tests
//! can check which commands each menu offers and run them.
use crate::{
    commands::{Cmd, Menu},
    context_menu::Target,
    editor::Editor,
    figures::FigureKind,
    model::{DoublePos, Radical},
};
use eframe::egui::*;
use emath::Vec2 as V;

/// One menu entry.
#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    /// A registered command: label, shortcut, check mark and enabled state
    /// come from `commands::TABLE` and `Editor::enabled`.
    Cmd(Cmd),
    Sep,
    /// A submenu; disabled when the flag is false.
    Sub(&'static str, Vec<Item>, bool),
    /// A context action with its own text.
    Act {
        text: String,
        act: Act,
        on: Option<bool>,
        enabled: bool,
    },
    /// An existing panel drawn in place (submenus with their own widgets).
    Panel(Panel),
}
/// Embedded widget panels from other modules.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Panel {
    Recent,
    Samples,
    Export,
    DocumentStyle,
    ZoomPresets,
    PageAndUnits,
    /// Object ▸ Add Frame (WP-C `add_frame_menu`).
    AddFrame,
    Tlc,
    Query,
    TextSize,
    ArrowStyle,
    ArrowOptions,
    /// The full Colors menu body (WP-C `colors_submenu`).
    Colors,
    /// The Text menu body (WP-B `text_menu`).
    Text,
    /// Interpret Chemically, Show Atom ID, Font, Alignment, Analysis for an
    /// atom label (WP-B `atom_text_context`).
    AtomText(usize),
    /// Interpret Chemically, Auto-update, Font, Line Spacing, Analysis for a
    /// caption (WP-B `caption_text_context`).
    CaptionText(usize),
    /// Analysis ▸ linked captions (WP-B `analysis_menu`).
    Analysis,
    WindowTabs,
    AtomProperties,
    Isotope,
    Warnings(crate::warnings::Spot),
    /// Structure ▸ Reaction Numbering style (WP-F `reaction_numbering_menu`).
    ReactionNumbering,
    /// File ▸ Page Definition (WP-G `page_definition_menu`).
    PageDefinition,
    /// File ▸ Style Sheets: open and apply settings from (WP-G `style_sheet_menu`).
    StyleSheets,
    /// Enhanced Stereochemistry ▸ (WP-I `enhanced_menu`).
    EnhancedStereo,
    /// Bracket usage, repeat pattern, flip type and properties (WP-I
    /// `bracket_context_menu`).
    Bracket(usize),
    /// Apply Object Settings from ▸ saved style sheets (R4-3).
    ObjectSheets,
}
/// Context actions that are not menu-bar commands.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    EditLabel(usize),
    RepeatLabel(usize),
    CarbonLabel(usize),
    Charge(usize, Option<i32>),
    Radical(usize, Radical),
    AtomNumber(usize),
    /// Insert Generic Label: A, Q and X are query generics; M and R labels.
    Generic(usize, &'static str),
    /// Selects the molecule containing the atom, then runs the command.
    Molecule(usize, Cmd),
    BondKind(usize, u8),
    BondPos(usize, DoublePos),
    BondFront(usize, bool),
    /// Query bond type (index into `query::BOND_TYPES`).
    BondQuery(usize, u8),
    /// Query bond topology (index into `query::TOPOLOGY`).
    BondTopology(usize, u8),
    EditCaption(usize),
    Shadow(usize),
    BracketShape(usize, FigureKind),
    SymbolDelete(usize),
    SymbolFront(usize, bool),
    PlateAddLane(V),
    PlateDuplicateLane(V),
    PlateDeleteLane(V),
    PlateAddSpot(V),
    PlateFlag(V, PlateFlag),
    PlateEditor(V),
    PlateDelete(V),
    /// TLC spot styles/colours/ticks and gel actions (R4-7, `crate::chrom`).
    Chrom(V, crate::chrom::ChromAct),
    /// Add Frame: kind and shadow (WP-C).
    Frame(FigureKind, bool),
    /// Bond ▸ Reaction Center (WP-F).
    RxnCenter(usize, crate::reaction_flags::RxnCenter),
    /// Atom ▸ Reaction Stereo (WP-F).
    RxnStereo(usize, crate::reaction_flags::RxnStereo),
    /// Atom ▸ Reaction Stereo ▸ Exact Change (WP-F).
    RxnChange(usize),
    /// File ▸ Document Settings… and canvas Document Properties (WP-G).
    DocumentSettings,
    /// Structure ▸ R-Logic… (WP-I).
    RLogic,
    /// Object Settings… for the selection or the clicked object (R4-3).
    ObjectSettings(Pick),
    /// Apply Object Settings from ▸ (R4-3).
    ApplyObjectSettings(Pick, crate::objsettings::Source),
    /// Stoichiometry grid context actions (R4-2).
    Grid(crate::stoich::GridAct),
    /// Translation, abundance, abnormal valence, link node and indicator
    /// toggles (R4-5, `crate::query_ext`).
    Query(crate::query_ext::QAct),
    /// Tables, annotations and attached data (R4-6, `crate::annotate`).
    Annot(crate::annotate::AnnotAct),
    /// Template strips, ChemDraw items and Document Properties (R5-5,
    /// `crate::migrate`).
    Migrate(crate::migrate::MAct),
    /// Plasmid map regions, markers and base pairs (R7-6,
    /// `crate::plasmid_edit`).
    Plasmid(crate::plasmid_edit::PAct),
    /// Mass Spec Analysis, overlays and integrals (R7-6,
    /// `crate::spectrum_ext`).
    Spectrum(crate::spectrum_ext::SAct),
    /// File ▸ Update / Close and Return of an embedded drawing (R7-5,
    /// `crate::ole_ui`).
    Ole(crate::ole_ui::OAct),
    /// Individual Definition of the selection (R9-5, `crate::pagedef_user`).
    PageDef(crate::pagedef_user::PdAct),
    /// The residue menu's Biopolymer submenu (R13-4, `crate::bio_display`).
    Bio(crate::bio_display::BioAct),
}
/// The object a context menu's Object Settings acts on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pick {
    Selection,
    Atom(usize),
    Bond(usize),
    Caption(usize),
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PlateFlag {
    Rf,
    Origin,
    Front,
    Borders,
}

fn act(text: impl Into<String>, act: Act) -> Item {
    Item::Act {
        text: text.into(),
        act,
        on: None,
        enabled: true,
    }
}
fn check(text: impl Into<String>, a: Act, on: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: a,
        on: Some(on),
        enabled: true,
    }
}
fn cmds(list: &[Cmd]) -> Vec<Item> {
    list.iter().map(|&c| Item::Cmd(c)).collect()
}
fn sub(title: &'static str, items: Vec<Item>) -> Item {
    Item::Sub(title, items, true)
}

pub const COPY_AS: [Cmd; 9] = [
    Cmd::CopyCdxml,
    Cmd::CopySmiles,
    Cmd::CopyMolV3000,
    Cmd::CopyMolfile,
    Cmd::CopyHelm,
    Cmd::CopyHelmNatural,
    Cmd::CopyInchi,
    Cmd::CopyInchiKey,
    Cmd::CopyImage,
];
pub const PASTE_SPECIAL: [Cmd; 8] = [
    Cmd::PasteSmiles,
    Cmd::PasteMol,
    Cmd::PasteHelm,
    Cmd::PasteInchi,
    Cmd::PasteFastaPeptide,
    Cmd::PasteFastaDna,
    Cmd::PasteFastaRna,
    Cmd::PasteBiopolymer,
];
pub const ALIGN: [Cmd; 6] = [
    Cmd::AlignLeft,
    Cmd::AlignHCenter,
    Cmd::AlignRight,
    Cmd::AlignTop,
    Cmd::AlignVCenter,
    Cmd::AlignBottom,
];
pub const DISTRIBUTE: [Cmd; 2] = [Cmd::DistributeH, Cmd::DistributeV];
pub const TEXT_STYLES: [Cmd; 7] = [
    Cmd::Plain,
    Cmd::Bold,
    Cmd::Italic,
    Cmd::Underline,
    Cmd::Formula,
    Cmd::Subscript,
    Cmd::Superscript,
];
pub const TEXT_ALIGN: [Cmd; 3] = [Cmd::FlushLeft, Cmd::Centered, Cmd::FlushRight];
#[cfg(test)]
/// Commands drawn by the Colors menu body (`Editor::colors_submenu`).
pub const COLORS_MENU: [Cmd; 12] = [
    Cmd::ColorForeground,
    Cmd::ColorBlack,
    Cmd::ColorRed,
    Cmd::ColorBlue,
    Cmd::ColorGreen,
    Cmd::ColorOrange,
    Cmd::ColorPurple,
    Cmd::ColorGray,
    Cmd::ColorOther,
    Cmd::ColorByElement,
    Cmd::HighlightBar,
    Cmd::RingFillBar,
];
#[cfg(test)]
/// Commands drawn by the Text menu body (`Editor::text_menu`).
pub const TEXT_MENU: [Cmd; 19] = [
    Cmd::Font,
    Cmd::SizeOther,
    Cmd::Plain,
    Cmd::Bold,
    Cmd::Italic,
    Cmd::Underline,
    Cmd::Formula,
    Cmd::Subscript,
    Cmd::Superscript,
    Cmd::FlushLeft,
    Cmd::Centered,
    Cmd::FlushRight,
    Cmd::Justified,
    Cmd::StackedAbove,
    Cmd::StackedBelow,
    Cmd::Automatic,
    Cmd::LineSpacing,
    Cmd::InterpretChemically,
    Cmd::CharacterMap,
];
/// Curves menu line styles and fills (WP-C).
pub const CURVE_STYLES: [Cmd; 8] = [
    Cmd::CurvePlain,
    Cmd::CurveDashed,
    Cmd::CurveBold,
    Cmd::CurveDoubled,
    Cmd::CurveClosed,
    Cmd::CurveFilled,
    Cmd::CurveShaded,
    Cmd::CurveFaded,
];
/// Curves menu arrowheads (WP-C).
pub const CURVE_TIPS: [Cmd; 6] = [
    Cmd::ArrowStartFull,
    Cmd::ArrowEndFull,
    Cmd::HalfStartLeft,
    Cmd::HalfStartRight,
    Cmd::HalfEndLeft,
    Cmd::HalfEndRight,
];
/// Add Frame entries: kind, shadow, menu text (WP-C).
pub const FRAMES: [(FigureKind, bool, &str); 8] = [
    (FigureKind::Brackets, false, "Brackets"),
    (FigureKind::Parentheses, false, "Parentheses"),
    (FigureKind::Braces, false, "Braces"),
    (FigureKind::Rectangle, false, "Rectangle"),
    (FigureKind::Rounded, false, "Rounded Rectangle"),
    (FigureKind::Ellipse, false, "Oval"),
    (FigureKind::Rectangle, true, "Rectangle with Shadow"),
    (FigureKind::Rounded, true, "Rounded Rectangle with Shadow"),
];
/// The Curves menu as items (WP-C styles, arrowheads, arrow style).
fn curves_items() -> Vec<Item> {
    let mut v = cmds(&CURVE_STYLES[..5]);
    v.push(Item::Sep);
    v.extend(cmds(&CURVE_STYLES[5..]));
    v.push(Item::Sep);
    v.extend(cmds(&CURVE_TIPS));
    v
}
fn colors() -> Item {
    sub("Colors", vec![Item::Panel(Panel::Colors)])
}
pub const TRANSFORMS: [Cmd; 6] = [
    Cmd::FlipH,
    Cmd::FlipV,
    Cmd::Rotate180H,
    Cmd::Rotate180V,
    Cmd::Rotate,
    Cmd::Scale,
];

/// Object Settings… and Apply Object Settings from ▸ (R4-3) for `pick`.
fn object_settings_items(e: &Editor, pick: Pick) -> Vec<Item> {
    use crate::objsettings::Source;
    let enabled = pick != Pick::Selection || crate::objsettings::applicable(&e.doc, &e.selection);
    vec![
        Item::Act {
            text: "Object Settings…".into(),
            act: Act::ObjectSettings(pick),
            on: None,
            enabled,
        },
        Item::Sub(
            "Apply Object Settings from",
            vec![
                act("Current Document", Act::ApplyObjectSettings(pick, Source::Document)),
                Item::Panel(Panel::ObjectSheets),
                act("Other…", Act::ApplyObjectSettings(pick, Source::Other)),
            ],
            enabled,
        ),
    ]
}

/// The menu-bar layout.
pub fn menu_layout(e: &Editor, menu: Menu) -> Vec<Item> {
    let mut v = menu_items(e, menu);
    crate::annotate::menu_extras(e, menu, &mut v);
    crate::perspective::menu_extras(menu, &mut v);
    crate::migrate::menu_extras(e, menu, &mut v);
    crate::splitter::menu_extras(menu, &mut v);
    crate::preview3d::menu_extras(menu, &mut v);
    crate::ole_ui::menu_extras(e, menu, &mut v);
    // R16-4: submenus that keep the menu on a 1366 × 768 screen at 150 %.
    crate::menu_fit::arrange(menu, &mut v);
    v
}
fn menu_items(e: &Editor, menu: Menu) -> Vec<Item> {
    use Cmd::*;
    let sel = e.selection.len() > 0;
    match menu {
        Menu::File => {
            let mut v = cmds(&[New, Open]);
            v.push(sub("Recent Files", vec![Item::Panel(Panel::Recent)]));
            v.push(sub("Open Samples", vec![Item::Panel(Panel::Samples)]));
            v.push(Item::Cmd(Close));
            v.push(Item::Sep);
            v.extend(cmds(&[Save, SaveAs, Revert]));
            v.push(sub("Export", vec![Item::Panel(Panel::Export)]));
            v.push(sub("Document Style", vec![Item::Panel(Panel::DocumentStyle)]));
            v.push(act("Document Settings…", Act::DocumentSettings));
            v.push(sub("Page Definition", vec![Item::Panel(Panel::PageDefinition)]));
            v.push(sub("Style Sheets", vec![Item::Panel(Panel::StyleSheets)]));
            v.push(Item::Sep);
            v.push(Item::Cmd(ListNicknames));
            v.push(Item::Cmd(BiomoleculeEditor));
            v.push(Item::Sep);
            v.extend(cmds(&[PageSetup, Print]));
            v.push(Item::Sep);
            v.push(Item::Cmd(Preferences));
            v.push(Item::Sep);
            v.push(Item::Cmd(Exit));
            v
        }
        Menu::Edit => {
            let mut v = cmds(&[Undo, Redo, Repeat]);
            v.push(Item::Sep);
            v.extend(cmds(&[Cut, Copy]));
            v.push(sub("Copy As", cmds(&COPY_AS)));
            v.push(Item::Cmd(Paste));
            v.push(sub("Paste Special", cmds(&PASTE_SPECIAL)));
            v.push(Item::Cmd(Clear));
            v.push(Item::Sep);
            v.extend(cmds(&[SelectAll, InvertSelection]));
            v.push(Item::Sep);
            v.push(Item::Cmd(InsertFile));
            crate::biopolymer::copy_as_extras(&mut v);
            v
        }
        Menu::View => {
            let mut v = cmds(&[ActualSize, ShowDocument, Magnify, Reduce]);
            v.push(sub("Zoom", vec![Item::Panel(Panel::ZoomPresets)]));
            v.push(Item::Sep);
            v.extend(cmds(&[Rulers, Crosshair, Grid, ShowWarnings]));
            v.push(Item::Cmd(ShowReactionInterpretation));
            v.push(sub("Page and Units", vec![Item::Panel(Panel::PageAndUnits)]));
            v.push(Item::Sep);
            v.extend(cmds(&[
                InfoWindow,
                PeriodicTable,
                ChemicalProperties,
                NmrWindow,
                AnalysisPanel,
                CharacterMap,
            ]));
            v.push(sub(
                "Toolbars",
                cmds(&[
                    Palette,
                    AtomBar,
                    ToolbarGeneral,
                    ToolbarStyle,
                    ToolbarObject,
                    ToolbarStructure,
                ]),
            ));
            v
        }
        Menu::Object => {
            let mut v = cmds(&[FixedLengths, FixedAngles]);
            v.push(Item::Sep);
            v.extend(cmds(&[Group, IntegralGroup, Ungroup, Join]));
            v.push(Item::Sep);
            v.extend(cmds(&[BringToFront, SendToBack]));
            v.push(Item::Sep);
            v.extend(cmds(&[Rotate180H, Rotate180V, FlipH, FlipV, Rotate, Scale]));
            v.push(sub("Align", cmds(&ALIGN)));
            v.push(sub("Distribute", cmds(&DISTRIBUTE)));
            v.push(Item::Cmd(CenterOnPage));
            v.push(Item::Sep);
            v.push(Item::Sub("Add Frame", vec![Item::Panel(Panel::AddFrame)], sel));
            v.push(Item::Sep);
            v.extend(object_settings_items(e, Pick::Selection));
            v
        }
        Menu::Structure => {
            let mut v = cmds(&[AtomProperties, BondProperties]);
            v.push(Item::Sep);
            v.extend(cmds(&[ExpandLabel, ContractLabel, DefineNickname]));
            // Biopolymer editing and sequence display (R12-H2).
            v.push(sub(
                "Biopolymer",
                cmds(&[
                    MonomerPalette,
                    // R14-4.
                    MonomerManager,
                    BioCyclize,
                    BioCrossLink,
                    BioAttachments,
                    BioExpandResidues,
                    BioContractResidues,
                    BioCleanUp,
                    BioTermini,
                    BioResidueIds,
                    BioColorByType,
                    BioZigZag,
                    BioBlocks,
                    BioToggleStyle,
                    BioSwitchStereo,
                    BioReplaceMonomer,
                    BioUnlinkedBranches,
                    // R13-4.
                    BioShowBonds,
                    BioLinearPeptide,
                    BioSelectBackbone,
                    BioMergeSidechains,
                    BioLineBreak,
                ]),
            ));
            v.push(Item::Sep);
            v.extend(cmds(&[
                CheckStructure,
                CleanUpStructure,
                CleanUpReaction,
                ToggleAromatic,
            ]));
            v.push(Item::Sep);
            v.extend(cmds(&[
                MapReactionAtoms,
                ClearReactionMap,
                AutonumberReaction,
                ClearReactionNumbers,
            ]));
            v.push(sub("Reaction Numbering", vec![Item::Panel(Panel::ReactionNumbering)]));
            v.push(Item::Sep);
            v.extend(cmds(&[AddMultiCenterAttachment, AddVariableAttachment]));
            v.push(Item::Sep);
            v.extend(cmds(&[
                ToggleHydrogens,
                ExpandHydrogens,
                CollapseHydrogens,
                ShowStereo,
                ShowAtomId,
            ]));
            v.push(sub("Enhanced Stereochemistry", vec![Item::Panel(Panel::EnhancedStereo)]));
            v.push(act("R-Logic…", Act::RLogic));
            v.push(Item::Sep);
            v.extend(cmds(&[NameToStructure, StructureToName, NmrWindow]));
            v.extend(cmds(crate::names_ui::STRUCTURE_MENU));
            v.extend(cmds(crate::stoich::STRUCTURE_MENU));
            v.push(sub("Analysis", vec![Item::Panel(Panel::Analysis)]));
            v.push(Item::Sep);
            v.extend(crate::query_ext::structure_menu());
            v.push(Item::Cmd(FindSubstructure));
            v.push(sub("Query", vec![Item::Panel(Panel::Query)]));
            v.push(Item::Cmd(InsertSequence));
            v.push(sub("TLC Plate", vec![Item::Panel(Panel::Tlc)]));
            v
        }
        Menu::Text => vec![Item::Panel(Panel::Text)],
        Menu::Curves => {
            let mut v = curves_items();
            v.push(Item::Sep);
            v.push(sub("Arrow Style", vec![Item::Panel(Panel::ArrowStyle)]));
            v.push(Item::Cmd(ReverseArrow));
            v
        }
        Menu::Colors => vec![Item::Panel(Panel::Colors)],
        Menu::Window => vec![Item::Cmd(Minimize), Item::Sep, Item::Panel(Panel::WindowTabs)],
        Menu::Help => vec![
            Item::Cmd(HelpContents),
            Item::Cmd(Shortcuts),
            Item::Sep,
            Item::Cmd(About),
        ],
    }
}

/// Molecule ▸ for the molecule containing atom `i`.
fn molecule(i: usize) -> Item {
    let on = |c: Cmd| act(crate::commands::label(c), Act::Molecule(i, c));
    sub(
        "Molecule",
        vec![
            act("Select", Act::Molecule(i, Cmd::SelectAll)),
            on(Cmd::CheckStructure),
            on(Cmd::CleanUpStructure),
            on(Cmd::CleanUpReaction),
            sub("Copy As", COPY_AS.iter().map(|&c| on(c)).collect()),
        ],
    )
}

/// Bond ▸ Reaction Center ▸ (WP-F `reaction_flags`).
fn reaction_center(e: &Editor, i: usize) -> Item {
    use crate::reaction_flags::RxnCenter;
    let now = e.reaction_center_of(Some(i));
    sub(
        "Reaction Center",
        RxnCenter::ALL
            .into_iter()
            .map(|c| check(c.title(), Act::RxnCenter(i, c), now == Some(c)))
            .collect(),
    )
}
/// Atom ▸ Reaction Stereo ▸ (WP-F `reaction_flags`).
fn reaction_stereo(e: &Editor, i: usize) -> Item {
    use crate::reaction_flags::RxnStereo;
    let now = e.reaction_stereo_of(Some(i));
    let mut v: Vec<Item> = RxnStereo::ALL
        .into_iter()
        .map(|s| check(s.title(), Act::RxnStereo(i, s), now == Some(s)))
        .collect();
    v.push(Item::Sep);
    v.push(check(
        "Exact Change",
        Act::RxnChange(i),
        e.doc.atoms[i].rxn.change,
    ));
    sub("Reaction Stereo", v)
}

/// Context-menu layout for a right-click target at world point `p`.
pub fn context_layout(e: &Editor, t: Target, p: V) -> Vec<Item> {
    if let Some(v) = crate::stoich::context_items(e, t, p) {
        return v;
    }
    let mut v = context_items(e, t, p);
    crate::annotate::context_extras(e, t, p, &mut v);
    crate::plasmid_edit::context_extras(e, t, p, &mut v);
    crate::spectrum_ext::context_extras(e, t, &mut v);
    crate::pagedef_user::context_extras(e, t, &mut v);
    // A residue's Biopolymer submenu (R13-4).
    crate::bio_display::context_extras(e, t, &mut v);
    v
}
fn context_items(e: &Editor, t: Target, p: V) -> Vec<Item> {
    let d = &e.doc;
    match t {
        Target::Canvas => {
            let mut v = cmds(&[Cmd::Undo, Cmd::Redo]);
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::Cut, Cmd::Copy, Cmd::Paste]));
            v.push(sub("Paste Special", cmds(&PASTE_SPECIAL)));
            v.push(Item::Cmd(Cmd::Clear));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::SelectAll, Cmd::InvertSelection]));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::NameToStructure, Cmd::InsertFile]));
            v.push(Item::Sep);
            v.push(act("Document Settings…", Act::DocumentSettings));
            v.push(act("Document Properties…", Act::Migrate(crate::migrate::MAct::DocProperties)));
            v
        }
        Target::Selection => {
            let frames = FRAMES
                .iter()
                .map(|&(k, shadow, name)| act(name, Act::Frame(k, shadow)))
                .collect();
            let mut v = vec![
                sub("Align", cmds(&ALIGN)),
                sub("Distribute", cmds(&DISTRIBUTE)),
                sub("Add Frame", frames),
                Item::Cmd(Cmd::Join),
                sub("Group", cmds(&[Cmd::Group, Cmd::Ungroup, Cmd::IntegralGroup])),
                Item::Sep,
                Item::Cmd(Cmd::BringToFront),
                Item::Cmd(Cmd::SendToBack),
                Item::Sep,
            ];
            v.extend(cmds(&TRANSFORMS));
            v.push(Item::Cmd(Cmd::CenterOnPage));
            v.push(colors());
            v.extend(cmds(&[Cmd::HighlightBar, Cmd::RingFillBar]));
            if !e.selection.figures.is_empty() || !e.selection.arrows.is_empty() {
                v.push(sub("Curves", curves_items()));
            }
            v.push(sub("Analysis", vec![Item::Panel(Panel::Analysis)]));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::AddMultiCenterAttachment, Cmd::AddVariableAttachment]));
            v.push(Item::Sep);
            v.extend(object_settings_items(e, Pick::Selection));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::Cut, Cmd::Copy, Cmd::Clear]));
            v
        }
        Target::Atom(i) => {
            let a = &d.atoms[i];
            let last = &e.labels.last;
            let mut v = vec![act("Edit Label…", Act::EditLabel(i))];
            v.push(Item::Act {
                text: if last.is_empty() {
                    "Repeat Label".into()
                } else {
                    format!("Repeat Label \"{last}\"")
                },
                act: Act::RepeatLabel(i),
                on: None,
                enabled: !last.is_empty(),
            });
            v.extend(cmds(&[Cmd::ExpandLabel, Cmd::ContractLabel]));
            if a.e == "C" {
                v.push(check(
                    "Terminal Carbon Label",
                    Act::CarbonLabel(i),
                    a.show_c == Some(true),
                ));
            }
            v.push(crate::query_ext::generic_label_menu(i));
            v.push(Item::Sep);
            v.push(Item::Cmd(Cmd::AtomProperties));
            v.push(sub("Atom Properties", vec![Item::Panel(Panel::AtomProperties)]));
            v.push(sub("Isotope", vec![Item::Panel(Panel::Isotope)]));
            v.push(sub(
                "Charge",
                vec![
                    act("Increase (+)", Act::Charge(i, Some(1))),
                    act("Decrease (−)", Act::Charge(i, Some(-1))),
                    act("Neutral", Act::Charge(i, None)),
                ],
            ));
            v.push(sub(
                "Radical",
                [Radical::None, Radical::Singlet, Radical::Doublet, Radical::Triplet]
                    .into_iter()
                    .map(|r| check(format!("{r:?}"), Act::Radical(i, r), a.radical == r))
                    .collect(),
            ));
            v.push(molecule(i));
            v.push(Item::Sep);
            v.push(Item::Panel(Panel::AtomText(i)));
            v.push(Item::Sep);
            v.push(colors());
            v.extend(cmds(&[Cmd::HighlightBar, Cmd::RingFillBar]));
            v.extend(cmds(&[Cmd::AddMultiCenterAttachment, Cmd::AddVariableAttachment]));
            v.push(Item::Sep);
            v.push(check("Show Atom Number", Act::AtomNumber(i), a.number.visible()));
            v.push(Item::Cmd(Cmd::ShowStereo));
            v.push(reaction_stereo(e, i));
            v.push(sub("Enhanced Stereochemistry", vec![Item::Panel(Panel::EnhancedStereo)]));
            v.extend(crate::query_ext::atom_context(e, i));
            v.push(Item::Sep);
            v.push(Item::Panel(Panel::Warnings(crate::warnings::Spot::Atom(i))));
            v.push(Item::Sep);
            v.extend(object_settings_items(e, Pick::Atom(i)));
            v.push(Item::Sep);
            v.push(Item::Cmd(Cmd::Clear));
            v
        }
        Target::Bond(i) => {
            let current = d.bonds[i].2;
            let mut v = vec![];
            for (group, list) in [
                ("Single", &crate::context_menu::SINGLE[..]),
                ("Double", &crate::context_menu::DOUBLE[..]),
            ] {
                v.push(sub(
                    group,
                    list.iter()
                        .map(|&(name, k)| check(name, Act::BondKind(i, k), current == k))
                        .collect(),
                ));
            }
            for (name, k) in [("Triple", 3), ("Quadruple", 10)] {
                v.push(check(name, Act::BondKind(i, k), current == k));
            }
            let (qt, qtopo) = crate::query::decode(current);
            let query = crate::query::is_query_bond(current);
            v.push(sub(
                "Query",
                [3u8, 4, 5, 6]
                    .into_iter()
                    .map(|t| {
                        let name = crate::query::BOND_TYPES[t as usize];
                        check(name, Act::BondQuery(i, t), query && qt == t)
                    })
                    .collect(),
            ));
            v.push(sub(
                "Topology",
                crate::query::TOPOLOGY
                    .iter()
                    .enumerate()
                    .map(|(n, name)| check(*name, Act::BondTopology(i, n as u8), qtopo == n as u8))
                    .collect(),
            ));
            v.push(Item::Sep);
            let pos = d.meta(i).pos;
            v.push(Item::Sub(
                "Bond Position",
                [
                    ("Auto", DoublePos::Auto),
                    ("Left", DoublePos::Left),
                    ("Center", DoublePos::Center),
                    ("Right", DoublePos::Right),
                ]
                .into_iter()
                .map(|(name, q)| check(name, Act::BondPos(i, q), pos == q))
                .collect(),
                crate::model::int_order(current) == 2,
            ));
            v.push(act("Bring Bond to Front", Act::BondFront(i, true)));
            v.push(act("Send Bond to Back", Act::BondFront(i, false)));
            v.push(Item::Cmd(Cmd::BondProperties));
            v.push(reaction_center(e, i));
            v.extend(crate::query_ext::bond_context(e, i));
            v.push(colors());
            v.push(molecule(d.bonds[i].0));
            v.push(Item::Sep);
            v.push(Item::Panel(Panel::Warnings(crate::warnings::Spot::Bond(i))));
            v.push(Item::Sep);
            v.extend(object_settings_items(e, Pick::Bond(i)));
            v.push(Item::Sep);
            v.push(Item::Cmd(Cmd::Clear));
            v
        }
        Target::Arrow(i) => {
            let mut v = vec![
                sub("Arrow Style", vec![Item::Panel(Panel::ArrowStyle)]),
                Item::Cmd(Cmd::ReverseArrow),
                sub("Arrow Options", vec![Item::Panel(Panel::ArrowOptions)]),
                sub("Curves", cmds(&CURVE_TIPS)),
            ];
            v.extend(crate::stoich::arrow_items(e, i));
            v.push(Item::Sep);
            v.push(colors());
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::BringToFront, Cmd::SendToBack, Cmd::Clear]));
            v
        }
        Target::Caption(i) => {
            let mut v = vec![act("Edit Text…", Act::EditCaption(i)), Item::Sep];
            v.extend(cmds(&TEXT_STYLES));
            v.push(sub("Size", vec![Item::Panel(Panel::TextSize)]));
            v.push(sub("Alignment", cmds(&TEXT_ALIGN)));
            v.push(Item::Panel(Panel::CaptionText(i)));
            v.push(colors());
            v.push(Item::Sep);
            v.push(Item::Panel(Panel::Warnings(crate::warnings::Spot::Caption(i))));
            v.extend(object_settings_items(e, Pick::Caption(i)));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::BringToFront, Cmd::SendToBack, Cmd::Clear]));
            v
        }
        Target::Figure(i) => {
            let f = &d.figures[i];
            let mut v = vec![sub("Curves", curves_items())];
            if f.kind.closed() {
                v.push(check("Shadowed", Act::Shadow(i), f.shadow));
            }
            let shapes: &[FigureKind] = if f.kind.paired() {
                &[FigureKind::Brackets, FigureKind::Parentheses, FigureKind::Braces]
            } else if f.kind.single() {
                &[FigureKind::Bracket, FigureKind::Paren, FigureKind::Brace]
            } else {
                &[]
            };
            if !shapes.is_empty() {
                v.push(sub(
                    "Bracket Shape",
                    shapes
                        .iter()
                        .map(|&k| check(k.name(), Act::BracketShape(i, k), f.kind == k))
                        .collect(),
                ));
            }
            if f.kind.paired() {
                v.push(sub("Bracket Properties", vec![Item::Panel(Panel::Bracket(i))]));
            }
            v.push(colors());
            v.push(Item::Sep);
            v.extend(cmds(&TRANSFORMS));
            v.push(Item::Cmd(Cmd::CenterOnPage));
            v.push(Item::Sep);
            v.extend(cmds(&[Cmd::BringToFront, Cmd::SendToBack, Cmd::Clear]));
            v
        }
        Target::Symbol(j) => vec![
            act("Bring to Front", Act::SymbolFront(j, true)),
            act("Send to Back", Act::SymbolFront(j, false)),
            Item::Sep,
            act("Delete Symbol", Act::SymbolDelete(j)),
        ],
        Target::Plate => crate::chrom::context_items(e, p),
        // Filled by `crate::annotate::context_extras` (R4-6).
        Target::Table | Target::Data(_) => vec![],
    }
}

#[cfg(test)]
/// All commands in a layout, depth first.
pub fn flat_cmds(items: &[Item]) -> Vec<Cmd> {
    let mut out = vec![];
    for it in items {
        match it {
            Item::Cmd(c) => out.push(*c),
            Item::Sub(_, v, _) => out.extend(flat_cmds(v)),
            // Panels that draw one `item` per command.
            Item::Panel(Panel::Colors) => out.extend(COLORS_MENU),
            Item::Panel(Panel::Text) => out.extend(TEXT_MENU),
            _ => {}
        }
    }
    out
}
/// The items of the submenu called `title` (searched depth first).
#[cfg(test)]
pub fn submenu<'a>(items: &'a [Item], title: &str) -> Option<&'a [Item]> {
    items.iter().find_map(|it| match it {
        Item::Sub(t, v, _) if *t == title => Some(v.as_slice()),
        Item::Sub(_, v, _) => submenu(v, title),
        _ => None,
    })
}
/// The context actions in a layout, depth first.
#[cfg(test)]
pub fn flat_acts(items: &[Item]) -> Vec<(String, Act, bool)> {
    let mut out = vec![];
    for it in items {
        match it {
            Item::Act { text, act, enabled, .. } => out.push((text.clone(), act.clone(), *enabled)),
            Item::Sub(_, v, _) => out.extend(flat_acts(v)),
            _ => {}
        }
    }
    out
}

impl Editor {
    /// Selects the context menu's object for Object Settings unless the
    /// selection already holds it.
    fn pick_for_settings(&mut self, pick: Pick) {
        let s = &self.selection;
        let keep = match pick {
            Pick::Selection => true,
            Pick::Atom(i) => s.atoms.contains(&i),
            Pick::Bond(k) => {
                s.bonds.contains(&k)
                    || self.doc.bonds.get(k).is_some_and(|b| s.atoms.contains(&b.0) && s.atoms.contains(&b.1))
            }
            Pick::Caption(k) => s.notes.contains(&k),
        };
        if keep {
            return;
        }
        let mut s = crate::selection::Selection::default();
        match pick {
            Pick::Atom(i) if i < self.doc.atoms.len() => s.atoms = vec![i],
            Pick::Bond(k) if k < self.doc.bonds.len() => s.bonds = vec![k],
            Pick::Caption(k) if k < self.doc.notes.len() => s.notes = vec![k],
            _ => return,
        }
        self.selection = s
    }
    pub fn show_items(&mut self, ui: &mut Ui, ctx: &Context, items: &[Item]) {
        for it in items {
            // R16-4: where each item lands, for the menu layout test.
            let top = ui.cursor().top();
            let what = || format!("{it:?}").chars().take(80).collect::<String>();
            match it {
                Item::Cmd(c) => self.item(ui, ctx, *c),
                Item::Sep => {
                    ui.separator();
                }
                Item::Sub(title, v, enabled) => {
                    ui.add_enabled_ui(*enabled, |ui| {
                        let r = ui.menu_button(*title, |ui| {
                            crate::menu_fit::enter(title);
                            crate::menu_fit::body(ui, true, |ui| self.show_items(ui, ctx, v));
                            crate::menu_fit::leave();
                        });
                        crate::menu_fit::record(ui, &|| title.to_string(), r.response.rect.top(), *enabled);
                    });
                    continue;
                }
                Item::Act {
                    text,
                    act,
                    on,
                    enabled,
                } => {
                    let text = match on {
                        Some(true) => format!("✔ {text}"),
                        Some(false) => format!("    {text}"),
                        None => text.clone(),
                    };
                    if ui.add_enabled(*enabled, Button::new(text)).clicked() {
                        ui.close_menu();
                        self.act(act.clone(), ctx);
                    }
                }
                Item::Panel(p) => self.panel(ui, ctx, *p),
            }
            crate::menu_fit::record(ui, &what, top, false);
        }
    }
    fn panel(&mut self, ui: &mut Ui, ctx: &Context, p: Panel) {
        match p {
            Panel::Recent => self.recent_menu(ui),
            Panel::Samples => self.samples_menu(ui),
            Panel::Export => {
                for (label, ext) in [
                    ("CDXML (.cdxml)", "cdxml"),
                    ("CDX (.cdx)", "cdx"),
                    ("MDL Molfile", "mol"),
                    ("Reaction (.rxn)", "rxn"),
                    ("SDF by molecule", "sdf"),
                    ("SMILES", "smi"),
                    ("CML (.cml)", "cml"),
                    ("SVG drawing", "svg"),
                    ("PDF page", "pdf"),
                ] {
                    if ui.button(label).clicked() {
                        ui.close_menu();
                        self.save(ext, true);
                    }
                }
                self.rdf_export_items(ui);
                ui.separator();
                // PNG, BMP, TIF, JPG, GIF, EMF, EPS with dpi (WP-G).
                self.image_export_menu(ui);
            }
            Panel::DocumentStyle => self.style_menu(ui),
            Panel::ZoomPresets => self.zoom_presets(ui, ctx),
            Panel::PageAndUnits => self.view_menu(ui),
            Panel::AddFrame => self.add_frame_menu(ui),
            Panel::Colors => self.colors_submenu(ui, ctx),
            Panel::Text => self.text_menu(ui, ctx),
            Panel::AtomText(i) => self.atom_text_context(ui, i),
            Panel::CaptionText(i) => self.caption_text_context(ui, i),
            Panel::Analysis => self.analysis_menu(ui),
            Panel::Tlc => self.tlc_menu(ui),
            Panel::Query => self.query_menu(ui),
            Panel::TextSize => {
                for size in [8., 9., 10., 12., 14., 18., 24., 36.] {
                    if ui.button(format!("{size}")).clicked() {
                        self.cmds.action = Some("Text Size".into());
                        self.set_note_faces(|f, _| f.size = Some(size));
                        ui.close_menu()
                    }
                }
            }
            Panel::ArrowStyle => self.arrow_style_menu(ui),
            Panel::ArrowOptions => self.arrow_options(ui),
            Panel::WindowTabs => {
                for (i, name) in self.cmds.tabs.clone().into_iter().enumerate() {
                    if ui
                        .selectable_label(i == self.cmds.current_tab, format!("{}  {name}", i + 1))
                        .clicked()
                    {
                        self.cmds.switch_tab = Some(i);
                        ui.close_menu()
                    }
                }
                ui.add_enabled(false, Button::new("Next Drawing").shortcut_text("Ctrl+Tab"));
            }
            Panel::AtomProperties => self.atom_menu(ui),
            Panel::Isotope => self.isotope_menu(ui),
            Panel::Warnings(spot) => self.warning_menu(ui, spot),
            Panel::ReactionNumbering => self.reaction_numbering_menu(ui),
            Panel::PageDefinition => self.page_definition_menu(ui),
            Panel::StyleSheets => self.style_sheet_menu(ui),
            Panel::EnhancedStereo => self.enhanced_menu(ui),
            Panel::Bracket(k) => self.bracket_context_menu(ui, k),
            Panel::ObjectSheets => self.object_sheets_menu(ui),
        }
    }
    /// Runs a context action.
    pub fn act(&mut self, a: Act, ctx: &Context) {
        let mut d = self.doc.clone();
        let name: &str = match a {
            Act::EditLabel(i) => return self.open_label_editor(i),
            Act::Chrom(p, c) => return self.chrom_act(p, c),
            Act::DocumentSettings => return self.open_document_settings(),
            Act::Bio(b) => return self.bio_act(b),
            Act::ObjectSettings(pick) => {
                self.pick_for_settings(pick);
                return self.open_object_settings();
            }
            Act::ApplyObjectSettings(pick, src) => {
                self.pick_for_settings(pick);
                return self.apply_object_settings_from(src);
            }
            Act::Annot(x) => return self.annot_act(x),
            Act::Migrate(x) => return self.migrate_act(x),
            Act::Plasmid(x) => return self.plasmid_act(x, ctx),
            Act::Spectrum(x) => return self.spectrum_act(x),
            Act::Ole(x) => return self.ole_act(x),
            Act::PageDef(x) => return self.page_def_act(x),
            Act::RLogic => {
                self.query_search.dialogs.rlogic = true;
                return;
            }
            Act::Grid(g) => return crate::stoich::run(self, g, ctx),
            Act::Query(q) => return self.query_act(q),
            Act::RepeatLabel(i) => {
                self.cmds.action = Some("Atom Label".into());
                return self.repeat_label(i);
            }
            Act::CarbonLabel(_) => {
                self.cmds.action = Some("Carbon Label".into());
                return self.toggle_carbon_label();
            }
            Act::Charge(i, delta) => return self.set_charge(i, delta),
            Act::Radical(i, r) => return self.set_radical(i, r),
            Act::AtomNumber(i) => return self.toggle_atom_number(i),
            Act::Generic(i, l) => {
                use crate::query::{AtomQuery, Generic};
                let g = match l {
                    "A" => Generic::Any,
                    "Q" => Generic::Hetero,
                    "X" => Generic::Halogen,
                    _ if crate::query_ext::is_named(l) => return self.set_generic_name(i, l),
                    _ => {
                        self.cmds.action = Some("Generic Label".into());
                        return self.apply_label(&[i], l);
                    }
                };
                let atom = &mut d.atoms[i];
                let mut q = atom.query.as_deref().cloned().unwrap_or_default();
                q = AtomQuery {
                    generic: g,
                    list: vec![],
                    not: false,
                    name: String::new(),
                    ..q
                };
                atom.query = Some(Box::new(q));
                "Generic Label"
            }
            Act::Molecule(i, c) => {
                if i >= self.doc.atoms.len() {
                    return;
                }
                let mut s = crate::selection::Selection {
                    atoms: self.doc.component(i),
                    ..Default::default()
                };
                s.atoms.sort_unstable();
                self.selection = s;
                if c != Cmd::SelectAll {
                    self.exec(c, ctx);
                }
                return;
            }
            Act::BondKind(i, k) => return self.set_bond_kind(i, k),
            Act::BondPos(i, q) => {
                d.set_double_pos(i, q);
                "Bond Position"
            }
            Act::BondFront(i, front) => {
                if front {
                    d.bring_front(i);
                    "Bring Bond to Front"
                } else {
                    d.send_back(i);
                    "Send Bond to Back"
                }
            }
            Act::BondQuery(i, t) => {
                let (_, topo) = crate::query::decode(d.bonds[i].2);
                d.set_kind(i, crate::query::encode(t, topo));
                "Bond Query"
            }
            Act::BondTopology(i, topo) => {
                let k = d.bonds[i].2;
                let (t, _) = crate::query::decode(k);
                // A non-query bond keeps its order as the query type.
                let t = if crate::query::is_query_bond(k) {
                    t
                } else {
                    crate::model::int_order(k).clamp(1, 3) - 1
                };
                d.set_kind(i, crate::query::encode(t, topo));
                "Bond Topology"
            }
            Act::EditCaption(i) => {
                let at = self.doc.notes[i].0;
                return self.begin_caption(at, Some(i));
            }
            Act::Shadow(i) => {
                d.figures[i].shadow = !d.figures[i].shadow;
                "Shadow"
            }
            Act::BracketShape(i, k) => {
                d.figures[i].kind = k;
                "Bracket Shape"
            }
            Act::SymbolDelete(j) => {
                if j < d.symbols.len() {
                    crate::symbols::detach(&mut d, j)
                }
                "Delete Symbol"
            }
            Act::SymbolFront(j, front) => {
                if j < d.symbols.len() {
                    let s = d.symbols.remove(j);
                    if front {
                        d.symbols.push(s)
                    } else {
                        d.symbols.insert(0, s)
                    }
                }
                if front {
                    "Bring to Front"
                } else {
                    "Send to Back"
                }
            }
            Act::PlateAddLane(p) | Act::PlateDuplicateLane(p) | Act::PlateDeleteLane(p)
            | Act::PlateAddSpot(p) | Act::PlateFlag(p, _) => {
                let Some(k) = d.plate_at(p) else { return };
                let plate = &mut d.plates[k];
                let lane = plate.lane_at(p.x);
                self.tlc.active.set(Some(k));
                match a {
                    Act::PlateAddLane(_) => {
                        plate.add_lane();
                        "Add Lane"
                    }
                    Act::PlateDuplicateLane(_) => {
                        plate.duplicate_lane(lane);
                        "Duplicate Lane"
                    }
                    Act::PlateDeleteLane(_) => {
                        plate.remove_lane(lane);
                        "Delete Lane"
                    }
                    Act::PlateAddSpot(_) => {
                        let rf = (plate.rf_at(p.y) * 100.).round() / 100.;
                        plate.add_spot(lane, rf);
                        "Add Spot"
                    }
                    Act::PlateFlag(_, f) => {
                        let flag = match f {
                            PlateFlag::Rf => &mut plate.rf_labels,
                            PlateFlag::Origin => &mut plate.origin_line,
                            PlateFlag::Front => &mut plate.front_line,
                            PlateFlag::Borders => &mut plate.border,
                        };
                        *flag = !*flag;
                        "Plate Display"
                    }
                    _ => unreachable!(),
                }
            }
            Act::PlateEditor(p) => {
                self.tlc.active.set(self.doc.plate_at(p));
                self.tlc.open.set(true);
                return;
            }
            Act::PlateDelete(p) => {
                if !d.erase_plate_item(p) {
                    return;
                }
                "Delete Plate Item"
            }
            Act::Frame(k, shadow) => {
                self.cmds.action = Some("Add Frame".into());
                return self.add_frame(k, shadow);
            }
            Act::RxnCenter(i, c) => {
                self.set_reaction_center(Some(i), c);
                return;
            }
            Act::RxnStereo(i, s) => {
                self.set_reaction_stereo(Some(i), s);
                return;
            }
            Act::RxnChange(i) => return self.toggle_reaction_change(Some(i)),
        };
        self.cmds.action = Some(name.into());
        self.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::{menu_of, TABLE};
    use eframe::egui::vec2;

    #[test]
    fn every_command_sits_in_its_menu() {
        let e = Editor::default();
        // Commands that open from other places only.
        let elsewhere = [Cmd::ZoomOther];
        for row in TABLE {
            if elsewhere.contains(&row.0) {
                continue;
            }
            let menu = menu_of(row.0);
            let items = menu_layout(&e, menu);
            assert!(
                flat_cmds(&items).contains(&row.0),
                "{:?} missing from the {} menu",
                row.0,
                menu.title()
            );
        }
        // Placement parity rows of the backlog.
        let has = |m: Menu, c: Cmd| flat_cmds(&menu_layout(&e, m)).contains(&c);
        for c in [
            Cmd::AtomProperties,
            Cmd::BondProperties,
            Cmd::ExpandLabel,
            Cmd::ContractLabel,
            Cmd::DefineNickname,
            Cmd::NmrWindow,
        ] {
            assert!(has(Menu::Structure, c), "{c:?}");
        }
        for c in [Cmd::ListNicknames, Cmd::Revert] {
            assert!(has(Menu::File, c), "{c:?}");
        }
        assert!(has(Menu::Edit, Cmd::InsertFile));
        assert!(has(Menu::Help, Cmd::HelpContents) && has(Menu::Help, Cmd::Shortcuts));
        let file = menu_layout(&e, Menu::File);
        assert!(submenu(&file, "Recent Files").is_some());
        assert!(submenu(&file, "Open Samples").is_some());
        assert!(submenu(&menu_layout(&e, Menu::Structure), "Query").is_some());
        let tb = menu_layout(&e, Menu::View);
        let bars = flat_cmds(submenu(&tb, "Toolbars").unwrap());
        // General, Style, Object, Structure and Curves (R5-5) plus the
        // palette and atom bar.
        assert_eq!(bars.len(), 7);
    }

    fn molecules(n: usize) -> Editor {
        let mut e = Editor::default();
        for k in 0..n {
            let x = [0., 130., 400.][k % 3] + 600. * (k / 3) as f32;
            let y = [0., 37., -20.][k % 3];
            let a = e.doc.add(vec2(x, y), "C");
            let b = e.doc.add(vec2(x + 40., y + 10.), "C");
            e.doc.link(a, b, 1);
        }
        e
    }
    #[test]
    fn three_molecules_distribute_from_the_context_menu() {
        let ctx = Context::default();
        let mut e = molecules(3);
        e.select_all();
        let t = e.context_press(vec2(0., 0.));
        assert_eq!(t, Target::Selection);
        let (t, p) = e.cmds.context.unwrap();
        let items = context_layout(&e, t, p);
        let dist = submenu(&items, "Distribute").expect("Distribute ▸");
        assert!(flat_cmds(dist).contains(&Cmd::DistributeH));
        assert!(e.enabled(Cmd::DistributeH));
        assert!(e.exec(Cmd::DistributeH, &ctx));
        let c: Vec<f32> = (0..3).map(|i| e.doc.atoms[2 * i].p.x + 20.).collect();
        assert!(((c[1] - c[0]) - (c[2] - c[1])).abs() < 1e-3, "{c:?}");
        for title in ["Align", "Add Frame", "Group", "Colors"] {
            assert!(submenu(&items, title).is_some(), "{title}");
        }
        let all = flat_cmds(&items);
        for c in TRANSFORMS.iter().chain(&[Cmd::Join, Cmd::CenterOnPage, Cmd::BringToFront]) {
            assert!(all.contains(c), "{c:?}");
        }
        // Add Frame encloses the selection.
        let frames = flat_acts(submenu(&items, "Add Frame").unwrap());
        e.act(frames[0].1.clone(), &ctx);
        assert_eq!(e.doc.figures.len(), 1);
        // One molecule alone gets the atom menu.
        let mut one = molecules(1);
        one.select_all();
        assert_eq!(one.context_press(vec2(0., 0.)), Target::Atom(0));
    }
    #[test]
    fn symbol_is_targeted_before_its_atom() {
        let mut e = molecules(1);
        let j = crate::symbols::attach(&mut e.doc, 0, crate::symbols::SymKind::ALL[0], None);
        let at = e.doc.symbols[j].pos(&e.doc);
        assert_eq!(e.context_press(at), Target::Symbol(j));
        let ctx = Context::default();
        let items = context_layout(&e, Target::Symbol(j), at);
        let acts = flat_acts(&items);
        assert!(acts.iter().any(|a| a.1 == Act::SymbolFront(j, true)));
        e.act(Act::SymbolDelete(j), &ctx);
        assert!(e.doc.symbols.is_empty());
        assert_eq!(e.doc.atoms.len(), 2, "the atom stays");
    }
    #[test]
    fn atom_and_bond_menus() {
        let ctx = Context::default();
        let mut e = molecules(2);
        let Target::Atom(i) = e.context_press(vec2(0., 0.)) else {
            panic!()
        };
        let items = context_layout(&e, Target::Atom(i), V::ZERO);
        let generics = flat_acts(submenu(&items, "Insert Generic Label").unwrap());
        // The element-level generics plus the Reaxys submenus (R4-5).
        assert!(generics.len() >= 5);
        assert!(submenu(submenu(&items, "Insert Generic Label").unwrap(), "Cyclic").is_some());
        e.act(Act::Generic(i, "Q"), &ctx);
        assert_eq!(crate::query::label(&e.doc.atoms[i]), "Q");
        e.act(Act::Generic(i, "R"), &ctx);
        assert_eq!(e.doc.atoms[i].e, "R");
        let mol = submenu(&items, "Molecule").unwrap();
        assert!(flat_acts(mol).iter().any(|a| a.1 == Act::Molecule(i, Cmd::CleanUpStructure)));
        e.act(Act::Molecule(i, Cmd::SelectAll), &ctx);
        assert_eq!(e.selection.atoms, vec![0, 1], "only the clicked molecule");
        assert!(flat_cmds(&items).contains(&Cmd::AtomProperties));
        e.exec(Cmd::AtomProperties, &ctx);
        assert_eq!(e.keys.props, Some(crate::hotkeys::PropTarget::Atom(0)));
        // Bond: query types and topology.
        let Target::Bond(b) = e.context_press(vec2(20., 5.)) else {
            panic!()
        };
        let items = context_layout(&e, Target::Bond(b), V::ZERO);
        let q: Vec<String> = flat_acts(submenu(&items, "Query").unwrap())
            .into_iter()
            .map(|a| a.0)
            .collect();
        assert_eq!(q, ["Any", "S/D", "S/A", "D/A"]);
        assert!(submenu(&items, "Topology").is_some());
        assert!(flat_cmds(&items).contains(&Cmd::BondProperties));
        e.act(Act::BondQuery(b, 4), &ctx);
        assert_eq!(crate::query::decode(e.doc.bonds[b].2), (4, 0));
        e.act(Act::BondTopology(b, 1), &ctx);
        assert_eq!(crate::query::decode(e.doc.bonds[b].2), (4, 1));
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Bond Topology");
        e.exec(Cmd::BondProperties, &ctx);
        assert_eq!(e.keys.props, Some(crate::hotkeys::PropTarget::Bond(b)));
        // Canvas offers Clear and Convert Name to Structure.
        let canvas = flat_cmds(&context_layout(&e, Target::Canvas, V::ZERO));
        assert!(canvas.contains(&Cmd::Clear) && canvas.contains(&Cmd::NameToStructure));
    }
    #[test]
    fn wave_one_entries_are_wired() {
        let ctx = Context::default();
        let mut e = molecules(1);
        // Atom menu: colours, highlight / ring fill, attachments, text panel.
        let items = context_layout(&e, Target::Atom(0), V::ZERO);
        assert!(submenu(&items, "Colors").is_some());
        let all = flat_cmds(&items);
        for c in [
            Cmd::HighlightBar,
            Cmd::RingFillBar,
            Cmd::AddMultiCenterAttachment,
            Cmd::AddVariableAttachment,
        ] {
            assert!(all.contains(&c), "{c:?}");
        }
        assert!(items.contains(&Item::Panel(Panel::AtomText(0))));
        // Structure menu: attachments, Show Atom ID and Analysis.
        let st = menu_layout(&e, Menu::Structure);
        assert!(flat_cmds(&st).contains(&Cmd::AddMultiCenterAttachment));
        assert!(flat_cmds(&st).contains(&Cmd::ShowAtomId));
        assert!(submenu(&st, "Analysis").is_some());
        // Add Frame offers the shadowed rectangles and makes one.
        e.select_all();
        e.doc.add(vec2(300., 0.), "C");
        e.selection.atoms.push(2);
        let items = context_layout(&e, Target::Selection, V::ZERO);
        let frames = flat_acts(submenu(&items, "Add Frame").unwrap());
        assert_eq!(frames.len(), 8);
        e.act(frames[6].1.clone(), &ctx);
        let f = e.doc.figures.last().unwrap();
        assert!(f.shadow && f.kind == FigureKind::Rectangle);
        // Curves menu carries the WP-C styles and arrowheads.
        let curves = flat_cmds(&menu_layout(&e, Menu::Curves));
        for c in CURVE_STYLES.iter().chain(&CURVE_TIPS) {
            assert!(curves.contains(c), "{c:?}");
        }
    }
    #[test]
    fn wave_two_entries_are_wired() {
        let ctx = Context::default();
        let mut e = molecules(1);
        // File: Document Settings…, Page Definition, Style Sheets (WP-G).
        let file = menu_layout(&e, Menu::File);
        assert!(flat_acts(&file).iter().any(|a| a.1 == Act::DocumentSettings));
        assert!(submenu(&file, "Page Definition").is_some());
        assert!(submenu(&file, "Style Sheets").is_some());
        let canvas = context_layout(&e, Target::Canvas, V::ZERO);
        assert!(flat_acts(&canvas).iter().any(|a| a.0 == "Document Properties…"));
        // Structure: Enhanced Stereochemistry and R-Logic (WP-I), reaction
        // mapping and numbering (WP-F).
        let st = menu_layout(&e, Menu::Structure);
        assert!(submenu(&st, "Enhanced Stereochemistry").is_some());
        assert!(flat_cmds(&st).contains(&Cmd::MapReactionAtoms));
        e.act(Act::RLogic, &ctx);
        assert!(e.query_search.dialogs.rlogic);
        // Atom: Enhanced Stereochemistry and Reaction Stereo; Molecule ▸
        // Copy As carries HELM and InChI (WP-A).
        let atom = context_layout(&e, Target::Atom(0), V::ZERO);
        assert!(submenu(&atom, "Enhanced Stereochemistry").is_some());
        assert!(submenu(&atom, "Reaction Stereo").is_some());
        let names: Vec<String> = flat_acts(submenu(&atom, "Copy As").unwrap())
            .into_iter()
            .map(|a| a.0)
            .collect();
        assert!(names.len() == COPY_AS.len());
        assert!(COPY_AS.contains(&Cmd::CopyHelm) && COPY_AS.contains(&Cmd::CopyInchi));
        // Paired brackets offer the WP-I bracket properties.
        e.doc.figures.push(crate::figures::Figure::new(
            FigureKind::Brackets,
            vec2(-40., -40.),
            vec2(80., 60.),
            Default::default(),
        ));
        let items = context_layout(&e, Target::Figure(0), V::ZERO);
        assert_eq!(
            submenu(&items, "Bracket Properties"),
            Some(&[Item::Panel(Panel::Bracket(0))][..])
        );
    }
    #[test]
    fn figure_bracket_and_plate_menus() {
        let ctx = Context::default();
        let mut e = Editor::default();
        e.doc.figures.push(crate::figures::Figure::new(
            FigureKind::Brackets,
            vec2(0., 0.),
            vec2(80., 60.),
            Default::default(),
        ));
        e.doc.figures.push(crate::figures::Figure::new(
            FigureKind::Rectangle,
            vec2(200., 0.),
            vec2(280., 60.),
            Default::default(),
        ));
        let items = context_layout(&e, Target::Figure(0), V::ZERO);
        assert!(submenu(&items, "Bracket Shape").is_some());
        e.act(Act::BracketShape(0, FigureKind::Braces), &ctx);
        assert_eq!(e.doc.figures[0].kind, FigureKind::Braces);
        let items = context_layout(&e, Target::Figure(1), V::ZERO);
        let all = flat_cmds(&items);
        for c in TRANSFORMS.iter().chain(&[Cmd::CenterOnPage]) {
            assert!(all.contains(c), "{c:?}");
        }
        e.act(Act::Shadow(1), &ctx);
        assert!(e.doc.figures[1].shadow);
        // TLC plate.
        e.doc.plates.push(crate::tlc::Plate::new(vec2(500., 0.), 2));
        let mid = vec2(500. + e.doc.plates[0].size.x * 0.25, 100.);
        assert_eq!(e.context_press(mid), Target::Plate);
        let items = context_layout(&e, Target::Plate, mid);
        let names: Vec<String> = flat_acts(&items).into_iter().map(|a| a.0).collect();
        for n in ["Add Lane", "Duplicate Lane", "Delete Lane", "Add Spot", "Show Rf", "Show Origin", "Show Borders"] {
            assert!(names.iter().any(|x| x == n), "{n}");
        }
        e.act(Act::PlateAddSpot(mid), &ctx);
        assert_eq!(e.doc.plates[0].lanes[0].spots.len(), 1);
        e.act(Act::PlateDuplicateLane(mid), &ctx);
        assert_eq!(e.doc.plates[0].lanes.len(), 3);
        assert_eq!(e.doc.plates[0].lanes[1].spots.len(), 1);
        e.act(Act::PlateFlag(mid, PlateFlag::Rf), &ctx);
        assert!(!e.doc.plates[0].rf_labels);
        e.act(Act::PlateDeleteLane(mid), &ctx);
        assert_eq!(e.doc.plates[0].lanes.len(), 2);
    }
}
