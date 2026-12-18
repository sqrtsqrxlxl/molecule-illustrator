//! CDX binary exchange (the "ChemDraw Interchange Format").
//!
//! CDX and CDXML encode the same object tree: every CDXML element is a CDX
//! object (tag 0x8000 and up, followed by a 32-bit id) and every attribute a
//! property (16-bit tag, 16-bit length, value). Bondpaper therefore writes
//! CDX by encoding its own CDXML ([`Doc::cdxml`]) and reads CDX by decoding to
//! CDXML and running the CDXML reader, so both formats carry the whole
//! drawing: structures, captions, arrows, graphics, symbols, ring circles,
//! groups, TLC plates, colours and document settings.
//!
//! Attributes with a known binary property are written in their binary form
//! (coordinates in 1/65536 pt, enumerations as numbers, styled text as a
//! CDXString). Attributes without one are kept in a private property
//! (Bondpaper-only, ignored by other readers), so a CDX written by Bondpaper
//! reads back exactly. Properties and objects this reader does not know are
//! skipped.
use crate::{
    files::{escape, Result},
    model::Doc,
};

/// The 28-byte CDX header: signature, byte-order mark and 16 reserved
/// bytes (as ChemDraw writes it; R6-1).
pub const HEADER: &[u8] = b"VjCD0100\x04\x03\x02\x01\0\0\0\0\0\0\0\0\0\0\0\0\0\0\0\0";
/// The object stream after the header. Accepts ChemDraw's 28-byte header,
/// the 22-byte header older Bondpaper versions wrote, and documents whose
/// document object tag is left out (style sheets) (R6-1).
fn body(data: &[u8]) -> Result<std::borrow::Cow<'_, [u8]>> {
    if !data.starts_with(b"VjCD") || data.len() < 22 {
        return Err("Expected a CDX binary document".into());
    }
    let doc_at = |i: usize| data.get(i..i + 2) == Some(&[0x00, 0x80][..]);
    if doc_at(28) {
        Ok(std::borrow::Cow::Borrowed(&data[28..]))
    } else if doc_at(22) {
        Ok(std::borrow::Cow::Borrowed(&data[22..]))
    } else if data.len() >= 28 && data[22..28].iter().all(|&b| b == 0) {
        let mut v = vec![0x00, 0x80, 0, 0, 0, 0];
        v.extend_from_slice(&data[28..]);
        Ok(std::borrow::Cow::Owned(v))
    } else {
        Err("Expected a CDX document object".into())
    }
}
thread_local! {
    /// True while decoding a CDX written by Bondpaper before round 6 (3D
    /// points z, y, x; arrowheads in `LEGACY_PROPS`).
    static LEGACY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// True while decoding a CDX that carries Bondpaper's mark (R12-2).
    static OURS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}
/// Private property: `name\0value` (UTF-8) for an attribute without a binary form.
const PRIVATE_ATTR: u16 = 0x7bd0;
/// Private property: element name of a private object.
const PRIVATE_NAME: u16 = 0x7bd1;
/// Private object for an element without a CDX object type.
const PRIVATE_OBJECT: u16 = 0xc0bd;
/// CDX tag of `<page>`.
const PAGE_OBJECT: u16 = 0x8001;
const TEXT: u16 = 0x0700;
/// The same styled text with UTF-8 characters (ChemDraw 23, R12-2).
const UTF8_TEXT: u16 = 0x0709;
const REPRESENTS: u16 = 0x000e;
const FONT_TABLE: u16 = 0x0100;
const COLOR_TABLE: u16 = 0x0300;
const LABEL_STYLE: u16 = 0x080a;
const CAPTION_STYLE: u16 = 0x080b;
const MAX_DEPTH: usize = 64;

const OBJECTS: &[(&str, u16)] = &[
    ("CDXML", 0x8000),
    ("page", 0x8001),
    ("group", 0x8002),
    ("fragment", 0x8003),
    ("n", 0x8004),
    ("b", 0x8005),
    ("t", 0x8006),
    ("graphic", 0x8007),
    ("curve", 0x8008),
    ("embeddedobject", 0x8009),
    ("altgroup", 0x800a),
    ("templategrid", 0x800b),
    ("regnum", 0x800c),
    ("scheme", 0x800d),
    ("step", 0x800e),
    ("objectdefinition", 0x800f),
    ("spectrum", 0x8010),
    ("objecttag", 0x8011),
    ("sequence", 0x8013),
    ("crossreference", 0x8014),
    ("splitter", 0x8015),
    ("table", 0x8016),
    ("bracketedgroup", 0x8017),
    ("bracketattachment", 0x8018),
    ("crossingbond", 0x8019),
    ("border", 0x801a),
    ("geometry", 0x801b),
    ("constraint", 0x801c),
    ("tlcplate", 0x801d),
    ("tlclane", 0x801e),
    ("tlcspot", 0x801f),
    ("chemicalproperty", 0x8020),
    ("arrow", 0x8021),
    // BioDraw objects (R6-5); 0x8025 checked against ChemDraw's templates.
    ("bioshape", 0x8025),
    ("plasmidmap", 0x8026),
    ("plasmidmarker", 0x8027),
    ("plasmidregion", 0x8028),
    // Document properties (R11-3), as in a CDX saved by ChemDraw 23: the
    // collection is the document's last child (id 0), one object per
    // property.
    ("DocumentProperties", DOC_PROPERTIES),
    ("Property", DOC_PROPERTY),
    // R12-2: objects of ChemDraw 23's CDX, by pairing its CDX and CDXML of
    // the same Samples (annotations, the gel's plate, lanes, bands and value
    // markers, and coloured molecular areas).
    ("annotation", 0x802b),
    ("gepplate", 0x802c),
    ("gepband", 0x802d),
    ("marker", 0x802e),
    ("geplane", 0x802f),
    ("ColoredMolecularArea", 0x8032),
];
const DOC_PROPERTIES: u16 = 0x8030;
const DOC_PROPERTY: u16 = 0x8031;
/// A document property's value: a CDXString, the `<Property>` element's text.
const PROPERTY_VALUE: u16 = 0x1602;
const PROPERTY_RULES: Names = &[("Optional", 0), ("Recommended", 1), ("Required", 2)];
const PROPERTY_TYPES: Names = &[("String", 0), ("Integer", 1), ("Float", 2)];
/// Attributes of a document property (`Name` is ChemDraw's general name
/// property; only read and written here, where its meaning is certain).
const PROPERTY_PROPS: &[(&str, u16, Ty)] = &[
    ("Name", 0x0008, Str),
    ("Rule", 0x1600, Enum8(PROPERTY_RULES)),
    ("Type", 0x1601, Enum8(PROPERTY_TYPES)),
];

type Names = &'static [(&'static str, i32)];
#[derive(Clone, Copy)]
enum Ty {
    /// "x y" as CDXPoint2D (y, x).
    Point,
    /// "x y z" as CDXPoint3D (x, y, z, as ChemDraw stores it).
    Point3,
    /// "left top right bottom" as CDXRectangle (top, left, bottom, right).
    Rect,
    /// Even-length list of coordinates as a counted CDXPoint2D array.
    Points,
    /// One CDXCoordinate.
    Coord,
    I8,
    I16,
    U16,
    Id,
    /// An object id ChemDraw 23 writes in 2 bytes (an arrow's source and
    /// target, R12-2); 4 read too.
    ShortId,
    /// UINT16 count, then x, y, z per point (`CurvePoints3D`).
    Points3,
    /// Value × 10 as INT16.
    Tenths,
    /// Degrees × 65536 as INT32.
    Angle,
    /// "yes" / "no" as one byte.
    Bool,
    /// CDXString without style runs.
    Str,
    /// Counted INT16 list.
    I16List,
    /// Space-separated object ids as an INT32 array (R6-1).
    IdList,
    Enum8(Names),
    Enum16(Names),
    /// Space-separated flag names, OR-ed into an UINT16.
    Bits16(Names),
    /// One FLOAT64 (spectrum axes, R6-6).
    F64,
    /// A flag that is on when present: "yes" is a property without data,
    /// "no" leaves the property out (R9-R: `IgnoreWarnings`, trim marks).
    Implied,
    /// Raw bytes written as hexadecimal text (R9-R: `MacPrintInfo`).
    Hex,
    /// One unsigned byte (R12-2).
    U8,
    /// One INT32 written as a whole number (R12-2: plasmid positions,
    /// `AtomID`, picture sizes).
    I32,
    /// A string without a style-run count (R12-2: the `Name` of object tags
    /// and chemical properties as ChemDraw stores it); a value that starts
    /// with a run count is read as a CDXString.
    Text,
    /// A UINT16 count and that many INT32 object ids (R12-2: `Attachments`).
    CountedIds,
    /// Raw bytes written as base64 (R12-2: `CompressedEnhancedMetafile`).
    Base64,
    /// A line height: 0 "variable", 1 "auto", otherwise 1/20 pt (R12-2).
    LineHeight,
}
use Ty::*;

/// CIP descriptors ChemDraw stores on atoms (`AS`) and bonds (`BS`).
const ATOM_CIP: Names = &[("U", 0), ("N", 1), ("R", 2), ("S", 3), ("r", 4), ("s", 5), ("u", 6)];
const BOND_CIP: Names = &[("U", 0), ("N", 1), ("E", 2), ("Z", 3)];
const DRAWING_SPACE: Names = &[("pages", 0), ("poster", 1)];
/// Node `LabelDisplay` (R9-X); the installed templates carry 1–3 on nodes.
const LABEL_DISPLAY: Names = &[("Auto", 0), ("Left", 1), ("Center", 2), ("Right", 3), ("Above", 4), ("Below", 5), ("BestInitial", 6)];
/// Page properties whose CDXML names other objects use for something
/// else (a TLC spot's `Width`), so they are only read and written on pages.
const PAGE_PROPS: &[(&str, u16, Ty)] = &[
    ("Width", 0x0812, Coord),
    ("Height", 0x0813, Coord),
    ("DrawingSpace", 0x0811, Enum8(DRAWING_SPACE)),
    ("PageOverlap", 0x0814, Coord),
];
/// Template grid of a ChemDraw template document (R12-W): panes per row
/// and column and their size. The tags overlap the spectrum's, so they
/// are only read and written on `<templategrid>`.
const TEMPLATE_GRID: u16 = 0x800b;
const TEMPLATE_GRID_PROPS: &[(&str, u16, Ty)] = &[
    ("PaneHeight", 0x1000, Coord),
    ("NumRows", 0x1001, I16),
    ("NumColumns", 0x1002, I16),
    ("Extent", 0x0202, Point),
];

const NODE_TYPES: Names = &[
    ("Unspecified", 0),
    ("Element", 1),
    ("ElementList", 2),
    ("ElementListNickname", 3),
    ("Nickname", 4),
    ("Fragment", 5),
    ("Formula", 6),
    ("GenericNickname", 7),
    ("AnonymousAlternativeGroup", 8),
    ("NamedAlternativeGroup", 9),
    ("MultiAttachment", 10),
    ("VariableAttachment", 11),
    ("ExternalConnectionPoint", 12),
    ("LinkNode", 13),
    // ChemDraw 23's HELM monomers (R15-2: fixtures 41a–44, the same
    // drawing saved as CDX and CDXML).
    ("Monomer", 14),
];
const RADICALS: Names = &[("None", 0), ("Singlet", 1), ("Doublet", 2), ("Triplet", 3)];
const ORDERS: Names = &[
    ("1", 0x1),
    ("2", 0x2),
    ("3", 0x4),
    ("4", 0x8),
    ("5", 0x10),
    ("6", 0x20),
    ("0.5", 0x40),
    ("1.5", 0x80),
    ("2.5", 0x100),
    ("3.5", 0x200),
    ("4.5", 0x400),
    ("5.5", 0x800),
    ("dative", 0x1000),
    ("ionic", 0x2000),
    ("hydrogen", 0x4000),
    ("threecenter", 0x8000),
];
const DISPLAY: Names = &[
    ("Solid", 0),
    ("Dash", 1),
    ("Hash", 2),
    ("WedgedHashBegin", 3),
    ("WedgedHashEnd", 4),
    ("Bold", 5),
    ("WedgeBegin", 6),
    ("WedgeEnd", 7),
    ("Wavy", 8),
    ("HollowWedgeBegin", 9),
    ("HollowWedgeEnd", 10),
    ("WavyWedgeBegin", 11),
    ("WavyWedgeEnd", 12),
    ("Dot", 13),
    ("DashDot", 14),
];
/// User-set double-bond positions carry 0x0100.
const DOUBLE: Names = &[("Center", 0x100), ("Right", 0x101), ("Left", 0x102)];
const JUSTIFY: Names = &[
    ("Right", -1),
    ("Left", 0),
    ("Center", 1),
    ("Full", 2),
    ("Above", 3),
    ("Below", 4),
    ("Auto", 5),
];
/// Label alignment of a node's text (R7-1; values from ChemDraw's CDX).
const LABEL_ALIGN: Names = &[
    ("Auto", 0),
    ("Left", 1),
    ("Center", 2),
    ("Right", 3),
    ("Above", 4),
    ("Below", 5),
    ("Best", 6),
];
const GRAPHIC: Names = &[
    ("Undefined", 0),
    ("Line", 1),
    ("Arc", 2),
    ("Rectangle", 3),
    ("Oval", 4),
    ("Orbital", 5),
    ("Bracket", 6),
    ("Symbol", 7),
];
const LINE: Names = &[("Solid", 0), ("Dashed", 1), ("Bold", 2), ("Wavy", 4)];
const ARROW_TYPE: Names = &[
    ("NoHead", 0),
    ("HalfHead", 1),
    ("FullHead", 2),
    ("Resonance", 4),
    ("Equilibrium", 8),
    ("Hollow", 16),
    ("RetroSynthetic", 32),
    ("NoGo", 64),
    ("Dipole", 128),
];
const RECTANGLE: Names = &[
    ("Plain", 0),
    ("RoundEdge", 1),
    ("Shadow", 2),
    ("Shaded", 4),
    ("Filled", 8),
    ("Dashed", 16),
    ("Bold", 32),
];
const OVAL: Names = &[
    ("Plain", 0),
    ("Circle", 1),
    ("Shaded", 2),
    ("Filled", 4),
    ("Dashed", 8),
    ("Bold", 16),
    ("Shadowed", 32),
];
const ORBITAL: Names = &[
    ("s", 0),
    ("oval", 1),
    ("lobe", 2),
    ("p", 3),
    ("hybridPlus", 4),
    ("hybridMinus", 5),
    ("dz2Plus", 6),
    ("dz2Minus", 7),
    ("dxy", 8),
    ("sShaded", 0x100),
    ("ovalShaded", 0x101),
    ("lobeShaded", 0x102),
    ("pShaded", 0x103),
    ("hybridPlusShaded", 0x104),
    ("hybridMinusShaded", 0x105),
    ("dz2PlusShaded", 0x106),
    ("dz2MinusShaded", 0x107),
    ("dxyShaded", 0x108),
    ("sFilled", 0x200),
    ("ovalFilled", 0x201),
    ("lobeFilled", 0x202),
    ("pFilled", 0x203),
    ("hybridPlusFilled", 0x204),
    ("hybridMinusFilled", 0x205),
    ("dz2PlusFilled", 0x206),
    ("dz2MinusFilled", 0x207),
    ("dxyFilled", 0x208),
];
const BRACKET: Names = &[
    ("RoundPair", 0),
    ("SquarePair", 1),
    ("CurlyPair", 2),
    ("Square", 3),
    ("Curly", 4),
    ("Round", 5),
];
const BRACKET_USAGE: Names = &[
    ("Unspecified", 0),
    ("Unused1", 1),
    ("Unused2", 2),
    ("SRU", 3),
    ("Monomer", 4),
    ("Mer", 5),
    ("Copolymer", 6),
    ("CopolymerAlternating", 7),
    ("CopolymerRandom", 8),
    ("CopolymerBlock", 9),
    ("Crosslink", 10),
    ("Graft", 11),
    ("Modification", 12),
    ("Component", 13),
    ("MixtureUnordered", 14),
    ("MixtureOrdered", 15),
    ("MultipleGroup", 16),
    ("Generic", 17),
    ("Anypolymer", 18),
];
const REPEAT_PATTERN: Names = &[("HeadToTail", 0), ("HeadToHead", 1), ("EitherUnknown", 2)];
const FLIP_TYPE: Names = &[("Unspecified", 0), ("NoFlip", 1), ("Flip", 2)];
const SYMBOL: Names = &[
    ("LonePair", 0),
    ("Electron", 1),
    ("RadicalCation", 2),
    ("RadicalAnion", 3),
    ("CirclePlus", 4),
    ("CircleMinus", 5),
    ("Dagger", 6),
    ("DoubleDagger", 7),
    ("Plus", 8),
    ("Minus", 9),
    ("Racemic", 10),
    ("Absolute", 11),
    ("Relative", 12),
];
const HEADS: Names = &[
    ("Unspecified", 0),
    ("None", 1),
    ("Full", 2),
    ("HalfLeft", 3),
    ("HalfRight", 4),
];
const HEAD_TYPE: Names = &[("Unspecified", 0), ("Solid", 1), ("Hollow", 2), ("Angle", 3)];
const FILL_TYPE: Names = &[("Unspecified", 0), ("None", 1), ("Solid", 2), ("Shaded", 4), ("Gradient", 8), ("Pattern", 16)];
/// Property numbers CDX files written by Bondpaper before round 6 used for
/// arrowheads (read back only).
const LEGACY_PROPS: &[(&str, u16, Ty)] = &[
    ("ArrowheadHead", 0x0a2f, Enum16(HEADS)),
    ("ArrowheadTail", 0x0a30, Enum16(HEADS)),
    ("ArrowShaftSpacing", 0x0a35, I16),
    ("EquilibriumRatio", 0x0a36, I16),
    ("ArrowheadType", 0x0a37, Enum16(HEAD_TYPE)),
];
/// Private document property marking CDX written with ChemDraw's numbering.
const MARK: &str = "#bondpaper-cdx";
/// BioDraw shape types (R6-5), in CDX order.
const BIO_SHAPES: Names = &[
    ("Undefined", 0),
    ("1SubstrateEnzyme", 1),
    ("2SubstrateEnzyme", 2),
    ("Receptor", 3),
    ("GProteinAlpha", 4),
    ("GProteinBeta", 5),
    ("GProteinGamma", 6),
    ("Immunoglobin", 7),
    ("IonChannel", 8),
    ("EndoplasmicReticulum", 9),
    ("Golgi", 10),
    ("MembraneLine", 11),
    ("MembraneArc", 12),
    ("MembraneEllipse", 13),
    ("MembraneMicelle", 14),
    ("DNA", 15),
    ("HelixProtein", 16),
    ("Mitochondrion", 17),
    ("Cloud", 18),
    ("tRNA", 19),
    ("RibosomeA", 20),
    ("RibosomeB", 21),
];

const PROPS: &[(&str, u16, Ty)] = &[
    ("Z", 0x000a, I16),
    // Warnings and their switch, CIP descriptors, document and page set-up
    // (R9-R). Numbers and value layouts as in ChemDraw's own template
    // files: 0x000f has no data on nodes and bonds, 0x0010 is a string with
    // an empty style-run count, 0x0437/0x060a are one byte (1 = N on
    // nearly every atom and bond), the page carries 0x0816/0x0818 as a
    // coordinate (36 pt) and 0x0819 without data, and the document 0x0800
    // as 120 bytes.
    ("IgnoreWarnings", 0x000f, Implied),
    ("Warning", 0x0010, Str),
    ("AS", 0x0437, Enum8(ATOM_CIP)),
    ("BS", 0x060a, Enum8(BOND_CIP)),
    ("MacPrintInfo", 0x0800, Hex),
    ("FractionalWidths", 0x080d, Bool),
    ("ShowAtomQuery", 0x043a, Bool),
    ("ShowAtomEnhancedStereo", 0x0445, Bool),
    ("ShowBondQuery", 0x060c, Bool),
    ("ShowBondRxn", 0x060f, Bool),
    ("HeaderPosition", 0x0816, Coord),
    ("FooterPosition", 0x0818, Coord),
    ("PrintTrimMarks", 0x0819, Implied),
    ("LabelDisplay", 0x0401, Enum8(LABEL_DISPLAY)),
    ("p", 0x0200, Point),
    ("xyz", 0x0201, Point3),
    ("BoundingBox", 0x0204, Rect),
    ("Head3D", 0x0207, Point3),
    ("Tail3D", 0x0208, Point3),
    ("TopLeft", 0x0209, Point),
    ("TopRight", 0x020a, Point),
    ("BottomRight", 0x020b, Point),
    ("BottomLeft", 0x020c, Point),
    ("Center3D", 0x020d, Point3),
    ("MajorAxisEnd3D", 0x020e, Point3),
    ("MinorAxisEnd3D", 0x020f, Point3),
    ("color", 0x0301, U16),
    ("bgcolor", 0x0302, U16),
    ("NodeType", 0x0400, Enum16(NODE_TYPES)),
    ("Element", 0x0402, I16),
    ("ElementList", 0x0403, I16List),
    ("Isotope", 0x0420, I16),
    ("Charge", 0x0421, I8),
    ("Radical", 0x0422, Enum8(RADICALS)),
    ("NumHydrogens", 0x042b, U16),
    ("GenericNickname", 0x0433, Str),
    ("AtomNumber", 0x0439, Str),
    ("ShowAtomNumber", 0x043c, Bool),
    ("Order", 0x0600, Bits16(ORDERS)),
    ("Display", 0x0601, Enum16(DISPLAY)),
    ("Display2", 0x0602, Enum16(DISPLAY)),
    ("DoublePosition", 0x0603, Enum16(DOUBLE)),
    ("B", 0x0604, Id),
    ("E", 0x0605, Id),
    ("Justification", 0x0701, Enum8(JUSTIFY)),
    // Caption wrap width in points (R8-T); a fractional width also goes in
    // a private property so that Bondpaper reads it back exactly.
    ("WordWrapWidth", 0x0703, I16),
    ("InterpretChemically", 0x0708, Bool),
    ("ChainAngle", 0x0803, Angle),
    ("BondSpacing", 0x0804, Tenths),
    ("BondLength", 0x0805, Coord),
    ("BoldWidth", 0x0806, Coord),
    ("LineWidth", 0x0807, Coord),
    ("MarginWidth", 0x0808, Coord),
    ("HashSpacing", 0x0809, Coord),
    ("GraphicType", 0x0a00, Enum16(GRAPHIC)),
    ("LineType", 0x0a01, Bits16(LINE)),
    ("ArrowType", 0x0a02, Bits16(ARROW_TYPE)),
    ("RectangleType", 0x0a03, Bits16(RECTANGLE)),
    ("OvalType", 0x0a04, Bits16(OVAL)),
    ("OrbitalType", 0x0a05, Enum16(ORBITAL)),
    ("BracketType", 0x0a06, Enum16(BRACKET)),
    ("SymbolType", 0x0a07, Enum16(SYMBOL)),
    ("HeadSize", 0x0a20, I16),
    ("AngularSize", 0x0a21, Tenths),
    ("CurvePoints", 0x0a23, Points),
    // Bracketed groups (R7-3: written as private properties before, so
    // ChemDraw saw brackets without their usage, repeat count or label).
    ("BracketUsage", 0x0a24, Enum8(BRACKET_USAGE)),
    ("PolymerRepeatPattern", 0x0a25, Enum8(REPEAT_PATTERN)),
    ("PolymerFlipType", 0x0a26, Enum8(FLIP_TYPE)),
    ("BracketedObjectIDs", 0x0a27, IdList),
    ("RepeatCount", 0x0a28, F64),
    ("ComponentOrder", 0x0a29, I16),
    ("SRULabel", 0x0a2a, Str),
    ("GraphicID", 0x0a2b, Id),
    ("BondID", 0x0a2c, Id),
    ("InnerAtomID", 0x0a2d, Id),
    // Arrowheads as ChemDraw numbers them (round-6 review: every arrow in
    // the installed .ctp files has 0x0a2f = type and 0x0a30/0x0a31 = centre
    // size and width; Bondpaper before had head, tail and type elsewhere,
    // see `LEGACY_PROPS`).
    ("ArrowheadType", 0x0a2f, Enum16(HEAD_TYPE)),
    ("ArrowheadCenterSize", 0x0a30, I16),
    ("ArrowheadWidth", 0x0a31, I16),
    // Shadowed rectangles (R8-F; between the arrowhead width and the shaft
    // spacing in ChemDraw's numbering).
    ("ShadowSize", 0x0a32, I16),
    ("ArrowShaftSpacing", 0x0a33, I16),
    ("EquilibriumRatio", 0x0a34, I16),
    ("ArrowheadHead", 0x0a35, Enum16(HEADS)),
    ("ArrowheadTail", 0x0a36, Enum16(HEADS)),
    ("FillType", 0x0a37, Enum16(FILL_TYPE)),
    // BioDraw shapes (R6-5). Shape type, size and fade numbers as stored
    // in ChemDraw's own template files; plasmid properties stay private.
    ("FadePercent", 0x0303, I16),
    ("BioShapeType", 0x0ac0, Enum16(BIO_SHAPES)),
    ("EnzymeReceptorSize", 0x0ac1, Coord),
    ("NeckWidth", 0x0ac2, Coord),
    ("CylinderWidth", 0x0ac3, Coord),
    ("CylinderHeight", 0x0ac4, Coord),
    ("CylinderDistance", 0x0ac5, Coord),
    ("PipeWidth", 0x0ac6, Coord),
    ("HelixProteinExtra", 0x0ac7, Coord),
    ("MembraneElementSize", 0x0ac8, Coord),
    ("MembraneStartAngle", 0x0ac9, Angle),
    ("MembraneEndAngle", 0x0aca, Angle),
    ("DNAWaveLength", 0x0acb, Coord),
    ("DNAWaveWidth", 0x0acc, Coord),
    ("DNAWaveOffset", 0x0acd, Coord),
    ("DNAWaveHeight", 0x0ace, Coord),
    ("GproteinUpperHeight", 0x0acf, Coord),
    // Reaction steps (R6-1).
    ("ReactionStepReactants", 0x0c01, IdList),
    ("ReactionStepProducts", 0x0c02, IdList),
    ("ReactionStepPlusses", 0x0c03, IdList),
    ("ReactionStepArrows", 0x0c04, IdList),
    ("ReactionStepObjectsAboveArrow", 0x0c05, IdList),
    ("ReactionStepObjectsBelowArrow", 0x0c06, IdList),
    ("ReactionStepAtomMap", 0x0c07, IdList),
    // 0x0c08 is the automatic map and 0x0c09 the manual one: confirmed on
    // 2026-12-17 by opening a Bondpaper CDX in ChemDraw 23 and saving it as
    // CDXML (a map written under 0x0c08 came back as ReactionStepAtomMapAuto).
    ("ReactionStepAtomMapAuto", 0x0c08, IdList),
    ("ReactionStepAtomMapManual", 0x0c09, IdList),
    // Display attributes (R7-1). Numbers checked against the CDX in the
    // installed ChemDraw templates: 0x0205 on texts holds degrees × 65536,
    // 0x0705 on node labels 1–5 (Left, Center, Right, Above, Below), the
    // document carries 0x043b/0x060d/0x0442–0x0444 as one byte each, pages
    // 0x080f/0x0810, bonds 0x0608/0x0609 and rounded rectangles 0x0a3c.
    ("RotationAngle", 0x0205, Id),
    ("LabelAlignment", 0x0705, Enum8(LABEL_ALIGN)),
    ("ShowAtomStereo", 0x043b, Bool),
    ("ShowTerminalCarbonLabels", 0x0442, Bool),
    ("ShowNonTerminalCarbonLabels", 0x0443, Bool),
    ("HideImplicitHydrogens", 0x0444, Bool),
    ("BeginAttach", 0x0608, I8),
    ("EndAttach", 0x0609, I8),
    ("ShowBondStereo", 0x060d, Bool),
    ("PrintMargins", 0x0802, Rect),
    ("WidthPages", 0x080f, I16),
    ("HeightPages", 0x0810, I16),
    ("CornerRadius", 0x0a3c, I16),
    // Spectra (R6-6); the data points are the element's text (`SPECTRUM_DATA`).
    ("XSpacing", 0x1000, F64),
    ("XLow", 0x1001, F64),
    ("XType", 0x1002, Enum16(crate::spectrum::XTYPE_NAMES)),
    ("YType", 0x1003, Enum16(crate::spectrum::YTYPE_NAMES)),
    ("XAxisLabel", 0x1004, Str),
    ("YAxisLabel", 0x1005, Str),
    ("Class", 0x1007, Enum16(crate::spectrum::CLASS_NAMES)),
    ("YLow", 0x1008, F64),
    ("YScale", 0x1009, F64),
    // R12-2: properties ChemDraw 23 writes, each confirmed by pairing the
    // objects of its own CDX with its CDXML of the same Sample (value
    // layouts and enumerations as found there).
    ("Visible", 0x0011, Bool),
    ("SupersededBy", 0x0013, Id),
    ("ShowPerspective", 0x0014, Bool),
    ("BoundsInParent", 0x0206, Rect),
    ("highlightColor", 0x0308, U16),
    ("Geometry", 0x0430, Enum8(GEOMETRY)),
    ("BondOrdering", 0x0431, IdList),
    ("Attachments", 0x0432, CountedIds),
    ("ExternalConnectionType", 0x0440, Enum8(EXTERNAL_CONNECTION)),
    ("NeedsClean", 0x0448, Implied),
    ("ResidueID", 0x0449, Str),
    ("ShowResidueID", 0x044a, Bool),
    ("ExternalConnectionNum", 0x044b, U8),
    ("AtomID", 0x044d, I32),
    ("ConnectionOrder", 0x0505, IdList),
    ("SequenceType", 0x0506, Enum8(SEQUENCE_TYPE)),
    ("BondCircularOrdering", 0x060b, IdList),
    ("CrossingBonds", 0x060e, IdList),
    ("Connectivity", 0x0610, Enum16(CONNECTIVITY)),
    ("LineHeight", 0x0702, LineHeight),
    ("LineStarts", 0x0704, I16List),
    ("LabelLineHeight", 0x0706, LineHeight),
    ("CaptionLineHeight", 0x0707, LineHeight),
    ("CaptionJustification", 0x080c, Enum8(JUSTIFY)),
    ("Magnification", 0x080e, I16),
    ("BondSpacingAbs", 0x0822, Coord),
    ("LabelJustification", 0x0823, Enum8(JUSTIFY)),
    ("AminoAcidTermini", 0x0828, Enum8(TERMINI)),
    ("ShowSequenceTermini", 0x0829, Bool),
    ("ShowSequenceBonds", 0x082a, Bool),
    ("ResidueWrapCount", 0x082b, U8),
    ("ResidueBlockCount", 0x082c, U8),
    ("ResidueZigZag", 0x082d, Bool),
    ("NumberResidueBlocks", 0x082e, Bool),
    ("ShowSequenceUnlinkedBranches", 0x0832, Bool),
    ("WindowIsZoomed", 0x0900, Implied),
    ("WindowPosition", 0x0901, Point),
    ("WindowSize", 0x0902, Point),
    ("CurveType", 0x0a08, I16),
    ("LipSize", 0x0a22, I16),
    ("Closed", 0x0a39, Implied),
    ("WindowsMetafile", 0x0a63, Hex),
    ("EnhancedMetafile", 0x0a65, Hex),
    ("CompressedEnhancedMetafile", 0x0a69, Base64),
    ("UncompressedEnhancedMetafileSize", 0x0a6d, I32),
    ("TIFF", 0x0a6f, Hex),
    ("PNG", 0x0a70, Hex),
    ("JPEG", 0x0a71, Hex),
    ("BasisObjects", 0x0b82, IdList),
    ("ChemicalPropertyType", 0x0bb0, I32),
    ("ChemicalPropertyDisplayID", 0x0bb1, Id),
    ("ChemicalPropertyIsActive", 0x0bb2, Implied),
    // The document's chemical-property captions, in ChemDraw's order.
    ("ChemPropName", 0x0bb4, Str),
    ("ChemPropFormula", 0x0bb5, Str),
    ("ChemPropExactMass", 0x0bb6, Str),
    ("ChemPropMolWt", 0x0bb7, Str),
    ("ChemPropMOverZ", 0x0bb8, Str),
    ("ChemPropAnalysis", 0x0bb9, Str),
    ("ChemPropBoilingPt", 0x0bba, Str),
    ("ChemPropMeltingPt", 0x0bbb, Str),
    ("ChemPropCritTemp", 0x0bbc, Str),
    ("ChemPropCritPres", 0x0bbd, Str),
    ("ChemPropCritVol", 0x0bbe, Str),
    ("ChemPropGibbs", 0x0bbf, Str),
    ("ChemPropLogP", 0x0bc0, Str),
    ("ChemPropMR", 0x0bc1, Str),
    ("ChemPropHenry", 0x0bc2, Str),
    ("ChemPropEForm", 0x0bc3, Str),
    ("ChemProptPSA", 0x0bc4, Str),
    ("ChemPropCLogP", 0x0bc5, Str),
    ("ChemPropCMR", 0x0bc6, Str),
    ("ChemPropLogS", 0x0bc7, Str),
    ("ChemPropPKa", 0x0bc8, Str),
    ("ChemPropID", 0x0bc9, Str),
    ("ChemPropFragmentLabel", 0x0bca, Str),
    ("RxnAutonumberStyle", 0x0c0a, Enum8(AUTONUMBER_STYLE)),
    ("RxnAutonumberStart", 0x0c0b, I16),
    ("RxnAutonumberFormat", 0x0c0c, Str),
    ("TagType", 0x0d00, Enum16(TAG_TYPE)),
    ("PositioningType", 0x0d06, Enum8(POSITIONING)),
    ("PositioningAngle", 0x0d07, Angle),
    ("PositioningOffset", 0x0d08, Point),
    ("Integral", 0x1100, Bool),
    ("NumberBasePairs", 0x1300, I32),
    ("RegionStart", 0x1304, I32),
    ("RegionEnd", 0x1305, I32),
    ("RegionOffset", 0x1306, I32),
    ("RingRadius", 0x1307, I32),
    ("Keyword", 0x1500, Str),
    ("Content", 0x1501, Str),
    ("EnhancedStereoType", 0x0446, Enum8(ENHANCED_STEREO)),
    ("EnhancedStereoGroupNum", 0x0447, I16),
    ("ArrowSource", 0x0a3e, ShortId),
    ("ArrowTarget", 0x0a3f, ShortId),
    // Hydrogen dot and dash on a bridgehead atom (the Bicyclics template).
    ("HDot", 0x042e, Implied),
    ("HDash", 0x042f, Implied),
    ("CurvePoints3D", 0x0a2e, Points3),
    ("Value", 0x0d05, I32),
    ("MarkerOffset", 0x1302, I32),
    ("MarkerAngle", 0x1303, I32),
    // Gel plates and bands.
    ("ShowBorders", 0x0aa4, Implied),
    ("ShowScale", 0x0ab3, Implied),
    ("UnitID", 0x0ab4, I32),
    ("StartRange", 0x0ab5, I32),
    ("EndRange", 0x0ab6, I32),
    ("ShowValue", 0x0ab7, Implied),
    ("BandValue", 0x0ab8, I32),
    ("LabelsAngle", 0x0ab9, I32),
    ("AxisWidth", 0x0aba, F64),
];
/// Properties whose number ChemDraw uses with another layout elsewhere,
/// by object (R12-2): `Name` is a CDXString on the document, plain text on
/// object tags and chemical properties; `Side` names a table border's side.
/// A property table: CDXML name, CDX number, value type.
type PropTable = &'static [(&'static str, u16, Ty)];
const LOCAL_PROPS: &[(u16, PropTable)] = &[
    // On the document 0x0c09 is a flag, not the steps' manual atom map: one
    // byte, where ChemDraw's CDXML of the same Samples has RxnAutonumberConditions.
    // MonomerRenderingStyle: R15-2, ChemDraw 23's CDX and CDXML of the
    // same biopolymer documents (fixtures 41a–44).
    (0x8000, &[("CreationProgram", 0x0003, Str), ("Name", 0x0008, Str), ("RxnAutonumberConditions", 0x0c09, Bool), ("MonomerRenderingStyle", 0x0833, Str)]),
    (PAGE_OBJECT, PAGE_PROPS),
    (DOC_PROPERTY, PROPERTY_PROPS),
    (0x8011, &[("Name", 0x0008, Text)]),
    (0x8020, &[("Name", 0x0008, Text)]),
    (0x8027, &[("Name", 0x0008, Text)]),
    (0x802e, &[("Name", 0x0008, Text)]),
    // A gel band's size in 1/65536 pt, as a whole number.
    (0x802d, &[("Width", 0x0812, I32), ("Height", 0x0813, I32)]),
    // A border's colour is one byte in ChemDraw 23's CDX (Vasopressin Peptides).
    (0x801a, &[("Side", 0x0825, Enum16(BORDER_SIDE)), ("color", 0x0301, U8)]),
    // Template grids (the .ctp templates): the pane size, rows and columns.
    (TEMPLATE_GRID, TEMPLATE_GRID_PROPS),
];
/// The object-specific properties of a CDX object (R12-2).
fn local_props(tag: u16) -> PropTable {
    LOCAL_PROPS.iter().find(|l| l.0 == tag).map_or(&[], |l| l.1)
}
/// Node geometry (R12-2; Tetrahedral = 7 confirmed).
const GEOMETRY: Names = &[
    ("Unknown", 0),
    ("1", 1),
    ("Linear", 2),
    ("Bent", 3),
    ("TrigonalPlanar", 4),
    ("TrigonalPyramidal", 5),
    ("SquarePlanar", 6),
    ("Tetrahedral", 7),
    ("TrigonalBipyramidal", 8),
    ("SquarePyramidal", 9),
    ("5", 10),
    ("Octahedral", 11),
    ("6", 12),
    ("7", 13),
    ("8", 14),
    ("9", 15),
    ("10", 16),
];
/// External connection point types (R12-2; Diamond 1, PolymerBead 3,
/// Peptide 6 and Terminus 9 confirmed).
const EXTERNAL_CONNECTION: Names = &[
    ("Unspecified", 0),
    ("Diamond", 1),
    ("Star", 2),
    ("PolymerBead", 3),
    ("Wavy", 4),
    ("Residue", 5),
    ("Peptide", 6),
    ("DNA", 7),
    ("RNA", 8),
    ("Terminus", 9),
    ("Sulfide", 10),
    ("Nucleotide", 11),
    ("UnlinkedBranch", 12),
];
/// Sequence fragments: ChemDraw's own table (R13-2, read from the
/// name/value pairs in CoreChemistryCommon.dll; Peptide3 and Biopolymer
/// also seen in ChemDraw's files).
const SEQUENCE_TYPE: Names = &[("Unknown", 0), ("Peptide", 1), ("Peptide1", 2), ("Peptide3", 3), ("DNA", 4), ("RNA", 5), ("Biopolymer", 6)];
const CONNECTIVITY: Names = &[("Unspecified", 0), ("Linear", 1), ("Bridged", 2), ("Staggered", 3), ("Cyclic", 4)];
/// ChemDraw 23 writes HOH (an older ChemDraw's H/OH for the same value is
/// kept as written, as a private property); NH2COOH (2) is the CDX
/// specification's name, not yet seen in ChemDraw's CDXML.
const TERMINI: Names = &[("HOH", 1), ("NH2COOH", 2)];
const AUTONUMBER_STYLE: Names = &[("Roman", 0)];
/// Object tag value types (R15-2: Double 1 and String 3 from the CDX
/// specification; String confirmed by ChemDraw 23's monomer tags, fixtures
/// 41a–44 saved as CDX and CDXML).
const TAG_TYPE: Names = &[("Unknown", 0), ("Double", 1), ("Long", 2), ("String", 3)];
/// The CDX layout of an object tag's `Value` for its `TagType` (R15-2: a
/// String tag's value is a CDXString, a Double an 8-byte float; else the
/// 4-byte integer of a Long).
fn tag_value_type(tag_type: Option<&str>) -> Ty {
    match tag_type {
        Some("String") => Str,
        Some("Double") => F64,
        _ => I32,
    }
}
/// Enhanced stereochemistry (R12-2; And = 4 confirmed).
const ENHANCED_STEREO: Names = &[("Unspecified", 0), ("None", 1), ("Absolute", 2), ("Or", 3), ("And", 4)];
const POSITIONING: Names = &[("angle", 1), ("offset", 2), ("absolute", 3)];
const BORDER_SIDE: Names = &[("top", 1), ("left", 2), ("bottom", 3), ("right", 4)];
/// Spectrum data points: FLOAT64 values, the `<spectrum>` element's text.
const SPECTRUM_DATA: u16 = 0x1006;
const CHARSETS: &[(&str, u16)] = &[
    ("iso-8859-1", 1252),
    ("windows-1252", 1252),
    ("utf-8", 65001),
    ("Symbol", 42),
    ("x-mac-roman", 10000),
    ("shift_jis", 932),
    ("Unknown", 0),
];

// ------------------------------------------------------------ text encoding

const CP1252: [u16; 32] = [
    0x20ac, 0x81, 0x201a, 0x192, 0x201e, 0x2026, 0x2020, 0x2021, 0x2c6, 0x2030, 0x160, 0x2039,
    0x152, 0x8d, 0x17d, 0x8f, 0x90, 0x2018, 0x2019, 0x201c, 0x201d, 0x2022, 0x2013, 0x2014,
    0x2dc, 0x2122, 0x161, 0x203a, 0x153, 0x9d, 0x17e, 0x178,
];
fn cp1252_byte(c: char) -> Option<u8> {
    let u = c as u32;
    if u < 0x80 || (0xa0..=0xff).contains(&u) {
        return Some(u as u8);
    }
    CP1252
        .iter()
        .position(|&x| u32::from(x) == u)
        .map(|i| 0x80 + i as u8)
}
fn cp1252_char(b: u8) -> char {
    match b {
        0x80..=0x9f => char::from_u32(u32::from(CP1252[(b - 0x80) as usize])).unwrap_or('?'),
        b => b as char,
    }
}
fn encode_text(s: &str, utf8: bool) -> Vec<u8> {
    if utf8 {
        s.as_bytes().to_vec()
    } else {
        s.chars().map(|c| cp1252_byte(c).unwrap_or(b'?')).collect()
    }
}
fn decode_text(b: &[u8], utf8: bool) -> String {
    if utf8 {
        String::from_utf8_lossy(b).into_owned()
    } else {
        b.iter().map(|&x| cp1252_char(x)).collect()
    }
}

// ------------------------------------------------------------ values

fn nums(s: &str) -> Option<Vec<f64>> {
    s.split_whitespace().map(|v| v.parse::<f64>().ok()).collect()
}
fn coord(v: f64) -> Option<[u8; 4]> {
    let x = (v * 65536.).round();
    (x.abs() < i32::MAX as f64).then(|| (x as i32).to_le_bytes())
}
fn number(v: f64) -> String {
    let s = format!("{v:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.into()
    }
}
fn i32_at(b: &[u8], i: usize) -> Option<i32> {
    Some(i32::from_le_bytes(b.get(i * 4..i * 4 + 4)?.try_into().ok()?))
}
fn coord_at(b: &[u8], i: usize) -> Option<f64> {
    i32_at(b, i).map(|v| v as f64 / 65536.)
}
fn name_value(names: Names, s: &str) -> Option<i32> {
    names.iter().find(|n| n.0 == s).map(|n| n.1)
}
fn value_name(names: Names, v: i32) -> Option<&'static str> {
    names.iter().find(|n| n.1 == v).map(|n| n.0)
}

fn encode(ty: Ty, s: &str, utf8: bool) -> Option<Vec<u8>> {
    let int = |lo: i64, hi: i64| s.trim().parse::<i64>().ok().filter(|v| (lo..=hi).contains(v));
    Some(match ty {
        Point => {
            let v = nums(s)?;
            (v.len() == 2).then_some(())?;
            [coord(v[1])?, coord(v[0])?].concat()
        }
        Point3 => {
            let v = nums(s)?;
            (v.len() == 3).then_some(())?;
            [coord(v[0])?, coord(v[1])?, coord(v[2])?].concat()
        }
        Rect => {
            let v = nums(s)?;
            (v.len() == 4).then_some(())?;
            [coord(v[1])?, coord(v[0])?, coord(v[3])?, coord(v[2])?].concat()
        }
        ShortId => match int(0, u32::MAX as i64)? {
            v @ 0..=0xffff => (v as u16).to_le_bytes().to_vec(),
            v => (v as u32).to_le_bytes().to_vec(),
        },
        Points3 => {
            let v = nums(s)?;
            if v.len() % 3 != 0 || v.len() / 3 > 4000 {
                return None;
            }
            let mut out = ((v.len() / 3) as u16).to_le_bytes().to_vec();
            for x in v {
                out.extend(coord(x)?);
            }
            out
        }
        Points => {
            let v = nums(s)?;
            if v.len() % 2 != 0 || v.len() / 2 > 4000 {
                return None;
            }
            let mut out = ((v.len() / 2) as u16).to_le_bytes().to_vec();
            for p in v.chunks_exact(2) {
                out.extend(coord(p[1])?);
                out.extend(coord(p[0])?);
            }
            out
        }
        Coord => coord(s.trim().parse().ok()?)?.to_vec(),
        I8 => vec![int(-128, 127)? as i8 as u8],
        I16 => (int(-32768, 32767)? as i16).to_le_bytes().to_vec(),
        U16 => (int(0, 65535)? as u16).to_le_bytes().to_vec(),
        Id => (int(0, u32::MAX as i64)? as u32).to_le_bytes().to_vec(),
        Tenths => {
            let v = (s.trim().parse::<f64>().ok()? * 10.).round();
            if v.abs() > 32767. {
                return None;
            }
            (v as i16).to_le_bytes().to_vec()
        }
        Angle => coord(s.trim().parse().ok()?)?.to_vec(),
        Bool => match s {
            "yes" => vec![1],
            "no" => vec![0],
            _ => return None,
        },
        Str => [vec![0, 0], encode_text(s, utf8)].concat(),
        I16List => {
            let v: Vec<i16> = s
                .split_whitespace()
                .map(|x| x.parse().ok())
                .collect::<Option<_>>()?;
            let mut out = (v.len() as u16).to_le_bytes().to_vec();
            for x in v {
                out.extend(x.to_le_bytes())
            }
            out
        }
        IdList => {
            let mut out = vec![];
            for x in s.split_whitespace() {
                out.extend(x.parse::<u32>().ok()?.to_le_bytes())
            }
            out
        }
        Enum8(names) => vec![name_value(names, s)? as i8 as u8],
        Enum16(names) => (name_value(names, s)? as u16).to_le_bytes().to_vec(),
        Bits16(names) => {
            let mut bits = 0;
            for t in s.split_whitespace() {
                bits |= name_value(names, t)?
            }
            (bits as u16).to_le_bytes().to_vec()
        }
        F64 => s.trim().parse::<f64>().ok().filter(|v| v.is_finite())?.to_le_bytes().to_vec(),
        Implied => match s {
            "yes" => vec![],
            _ => return None,
        },
        Hex => {
            let t = s.trim();
            if !t.len().is_multiple_of(2) || !t.bytes().all(|c| c.is_ascii_hexdigit()) {
                return None;
            }
            (0..t.len()).step_by(2).map(|i| u8::from_str_radix(&t[i..i + 2], 16).ok()).collect::<Option<Vec<u8>>>()?
        }
        U8 => vec![int(0, 255)? as u8],
        I32 => (int(i32::MIN as i64, i32::MAX as i64)? as i32).to_le_bytes().to_vec(),
        Text => encode_text(s, utf8),
        CountedIds => {
            let ids: Vec<u32> = s.split_whitespace().map(|x| x.parse().ok()).collect::<Option<_>>()?;
            let mut out = u16::try_from(ids.len()).ok()?.to_le_bytes().to_vec();
            for x in ids {
                out.extend(x.to_le_bytes())
            }
            out
        }
        // Only values the binary form keeps exactly; others stay private.
        Base64 => {
            let b = crate::cdxml_compat::base64(s)?;
            // Only text that comes back the same: ChemDraw's CDXML breaks
            // the base64 into lines, which a private property keeps.
            (base64_text(&b) == s).then_some(b)?
        }
        LineHeight => match s.trim() {
            "variable" => vec![0, 0],
            "auto" => vec![1, 0],
            v => {
                let x = v.parse::<f64>().ok()? * 20.;
                // Exact multiples of 1/20 pt written as they read back
                // ("3.9", not "3.90", which a private property keeps).
                if !(2. ..=65535.).contains(&x.round()) || (x - x.round()).abs() > 1e-6 || number(x.round() / 20.) != v {
                    return None;
                }
                (x.round() as u16).to_le_bytes().to_vec()
            }
        },
    })
}

/// Base64 text of raw bytes (standard alphabet, padded).
fn base64_text(b: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(b.len().div_ceil(3) * 4);
    for c in b.chunks(3) {
        let n = (u32::from(c[0]) << 16) | (u32::from(*c.get(1).unwrap_or(&0)) << 8) | u32::from(*c.get(2).unwrap_or(&0));
        for i in 0..4 {
            if i <= c.len() {
                out.push(A[(n >> (18 - 6 * i) & 63) as usize] as char)
            } else {
                out.push('=')
            }
        }
    }
    out
}

fn decode(ty: Ty, b: &[u8], utf8: bool) -> Option<String> {
    let short = || b.get(..2).map(|x| i16::from_le_bytes([x[0], x[1]]));
    let ushort = || b.get(..2).map(|x| u16::from_le_bytes([x[0], x[1]]));
    Some(match ty {
        Point => format!("{} {}", number(coord_at(b, 1)?), number(coord_at(b, 0)?)),
        // ChemDraw stores x, y, z; Bondpaper before round 6 (22-byte
        // header) wrote z, y, x (round-6 review).
        Point3 if LEGACY.with(|c| c.get()) => format!(
            "{} {} {}",
            number(coord_at(b, 2)?),
            number(coord_at(b, 1)?),
            number(coord_at(b, 0)?)
        ),
        Point3 => format!(
            "{} {} {}",
            number(coord_at(b, 0)?),
            number(coord_at(b, 1)?),
            number(coord_at(b, 2)?)
        ),
        Rect => format!(
            "{} {} {} {}",
            number(coord_at(b, 1)?),
            number(coord_at(b, 0)?),
            number(coord_at(b, 3)?),
            number(coord_at(b, 2)?)
        ),
        Points => {
            let n = ushort()? as usize;
            let rest = b.get(2..2 + n * 8)?;
            (0..n)
                .map(|i| Some(format!("{} {}", number(coord_at(rest, 2 * i + 1)?), number(coord_at(rest, 2 * i)?))))
                .collect::<Option<Vec<_>>>()?
                .join(" ")
        }
        Coord | Angle => number(coord_at(b, 0)?),
        I8 => (*b.first()? as i8).to_string(),
        I16 => short()?.to_string(),
        U16 => ushort()?.to_string(),
        Id => (i32_at(b, 0)? as u32).to_string(),
        ShortId if b.len() == 2 => ushort()?.to_string(),
        ShortId => (i32_at(b, 0)? as u32).to_string(),
        Points3 => {
            let n = ushort()? as usize;
            let rest = b.get(2..2 + n * 12)?;
            (0..3 * n).map(|i| coord_at(rest, i).map(number)).collect::<Option<Vec<_>>>()?.join(" ")
        }
        Tenths => number(f64::from(short()?) / 10.),
        Bool => match b.first() {
            None | Some(1..) => "yes".into(),
            Some(0) => "no".into(),
        },
        Implied => match b.first() {
            Some(0) => "no".into(),
            _ => "yes".into(),
        },
        Hex => b.iter().map(|x| format!("{x:02X}")).collect(),
        Str => {
            let runs = ushort()? as usize;
            decode_text(b.get(2 + runs * 10..)?, utf8)
        }
        I16List => {
            let n = ushort()? as usize;
            (0..n)
                .map(|i| {
                    let x = b.get(2 + i * 2..4 + i * 2)?;
                    Some(i16::from_le_bytes([x[0], x[1]]).to_string())
                })
                .collect::<Option<Vec<_>>>()?
                .join(" ")
        }
        IdList => b
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]).to_string())
            .collect::<Vec<_>>()
            .join(" "),
        Enum8(names) => value_name(names, i32::from(*b.first()? as i8))?.into(),
        Enum16(names) => {
            let v = ushort()?;
            value_name(names, i32::from(v))
                .or_else(|| value_name(names, i32::from(v as i16)))?
                .into()
        }
        Bits16(names) => {
            let v = i32::from(ushort()?);
            if v == 0 {
                return value_name(names, 0).map(Into::into);
            }
            let mut left = v;
            let mut out = vec![];
            for &(n, bit) in names {
                if bit != 0 && v & bit == bit {
                    out.push(n);
                    left &= !bit
                }
            }
            if left != 0 {
                return None;
            }
            out.join(" ")
        }
        F64 => {
            let x = f64::from_le_bytes(b.get(..8)?.try_into().ok()?);
            x.is_finite().then(|| format!("{x}"))?
        }
        U8 => b.first()?.to_string(),
        I32 => i32_at(b, 0)?.to_string(),
        Text => {
            // A CDXString (run count, runs, text) when the count fits.
            // (Text never starts with a control character, and a run count
            // is small.)
            match ushort().map(usize::from) {
                Some(n) if n < 64 && b.len() >= 2 + n * 10 => decode_text(&b[2 + n * 10..], utf8),
                _ => decode_text(b, utf8),
            }
        }
        CountedIds => {
            let n = usize::from(ushort()?);
            let rest = b.get(2..2 + n * 4)?;
            rest.chunks_exact(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]).to_string()).collect::<Vec<_>>().join(" ")
        }
        Base64 => base64_text(b),
        LineHeight => match ushort()? {
            0 => "variable".into(),
            1 => "auto".into(),
            v => number(f64::from(v) / 20.),
        },
    })
}

// ------------------------------------------------------------ CDXML -> CDX

fn object(out: &mut Vec<u8>, tag: u16, id: u32) {
    out.extend(tag.to_le_bytes());
    out.extend(id.to_le_bytes())
}
fn prop(out: &mut Vec<u8>, tag: u16, value: &[u8]) {
    out.extend(tag.to_le_bytes());
    if value.len() < 0xffff {
        out.extend((value.len() as u16).to_le_bytes());
    } else {
        out.extend(0xffffu16.to_le_bytes());
        out.extend((value.len() as u32).to_le_bytes());
    }
    out.extend(value)
}
/// Private name of an exact fractional wrap width (R8-T); the caption
/// reader prefers it to the rounded `WordWrapWidth`.
const WRAP_EXACT: &str = "BondpaperWordWrapWidth";

/// A fractional `WordWrapWidth`, rounded for the native INT16 property.
fn wrap_width(key: &str, value: &str) -> Option<i16> {
    let w = value.trim().parse::<f64>().ok().filter(|w| w.is_finite())?.round();
    (key == "WordWrapWidth" && (1. ..=32767.).contains(&w)).then_some(w as i16)
}

/// The native value ChemDraw should see for CDXML text that `encode` cannot
/// keep exactly (R12-0): a line height in another spelling or off the 1/20 pt
/// grid ("3.90", "3.33"), base64 broken into lines as ChemDraw's CDXML writes
/// it, and an older ChemDraw's `AminoAcidTermini="H/OH"` (the value ChemDraw
/// 23 calls HOH). The exact text still travels in a private property.
fn nearest(ty: Ty, s: &str) -> Option<Vec<u8>> {
    match ty {
        LineHeight => {
            let x = (s.trim().parse::<f64>().ok().filter(|v| v.is_finite())? * 20.).round();
            (2. ..=65535.).contains(&x).then(|| (x as u16).to_le_bytes().to_vec())
        }
        Base64 => crate::cdxml_compat::base64(s).filter(|b| !b.is_empty()),
        Enum8(names) if names == TERMINI && s.trim() == "H/OH" => Some(vec![1]),
        _ => None,
    }
}

fn private(out: &mut Vec<u8>, name: &str, value: &str) {
    prop(out, PRIVATE_ATTR, &[name.as_bytes(), &[0], value.as_bytes()].concat())
}
fn font_style(n: roxmltree::Node, prefix: &str) -> Option<Vec<u8>> {
    let get = |k: &str| n.attribute(format!("{prefix}{k}").as_str());
    if get("Font").is_none() && get("Size").is_none() && get("Face").is_none() {
        return None;
    }
    let font: u16 = get("Font").map_or(Some(0), |v| v.parse().ok())?;
    let face: u16 = get("Face").map_or(Some(0), |v| v.parse().ok())?;
    let size = get("Size").map_or(Some(0.), |v| v.parse::<f64>().ok())?;
    let size = (size * 20.).round();
    if !(0. ..=65535.).contains(&size) {
        return None;
    }
    Some(
        [font, face, size as u16, 0]
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect(),
    )
}
fn styled_text(n: roxmltree::Node, utf8: bool) -> Option<Vec<u8>> {
    let runs: Vec<roxmltree::Node> = n.children().filter(|c| c.has_tag_name("s")).collect();
    let mut text = vec![];
    let mut styles = vec![];
    if runs.is_empty() {
        let s: String = n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
        if s.trim().is_empty() {
            return None;
        }
        text = encode_text(&s.replace('\n', "\r"), utf8)
    }
    for s in runs {
        let start = u16::try_from(text.len()).ok()?;
        let num = |k: &str, scale: f64| -> Option<u16> {
            // A run without a colour has its text's or object's: a CDX
            // style always names one (R11-4).
            let own = if k == "color" { s.ancestors().find_map(|a| a.attribute(k)) } else { s.attribute(k) };
            let v = own.map_or(Some(0.), |v| v.parse::<f64>().ok())? * scale;
            (0. ..=65535.).contains(&v.round()).then_some(v.round() as u16)
        };
        for v in [
            start,
            num("font", 1.)?,
            num("face", 1.)?,
            num("size", 20.)?,
            num("color", 1.)?,
        ] {
            styles.extend(v.to_le_bytes())
        }
        // CDX separates lines with a carriage return (R12-2).
        let t: String = s.children().filter_map(|c| c.text()).collect::<String>().replace('\n', "\r");
        text.extend(encode_text(&t, utf8))
    }
    let mut out = ((styles.len() / 10) as u16).to_le_bytes().to_vec();
    out.extend(styles);
    out.extend(text);
    Some(out)
}
fn tables(n: roxmltree::Node, out: &mut Vec<u8>, utf8: bool) {
    let mut fonts: Vec<(u16, u16, String)> = n
        .children()
        .filter(|c| c.has_tag_name("fonttable"))
        .flat_map(|t| t.children())
        .filter(|f| f.has_tag_name("font"))
        .filter_map(|f| {
            let charset = f.attribute("charset").unwrap_or("Unknown");
            let code = CHARSETS
                .iter()
                .find(|c| c.0.eq_ignore_ascii_case(charset))
                .map_or(0, |c| c.1);
            Some((f.attribute("id")?.parse().ok()?, code, f.attribute("name")?.to_string()))
        })
        .collect();
    if utf8 {
        if fonts.is_empty() {
            fonts.push((3, 65001, "Arial".into()))
        }
        for f in &mut fonts {
            if f.1 != 42 {
                f.1 = 65001
            }
        }
    }
    if !fonts.is_empty() {
        let mut v = 1u16.to_le_bytes().to_vec(); // Windows
        v.extend((fonts.len() as u16).to_le_bytes());
        for (id, charset, name) in &fonts {
            let name = encode_text(name, utf8);
            v.extend(id.to_le_bytes());
            v.extend(charset.to_le_bytes());
            v.extend((name.len() as u16).to_le_bytes());
            v.extend(name);
        }
        prop(out, FONT_TABLE, &v)
    }
    let colors: Vec<[u16; 3]> = n
        .children()
        .filter(|c| c.has_tag_name("colortable"))
        .flat_map(|t| t.children())
        .filter(|c| c.has_tag_name("color"))
        .map(|c| {
            ["r", "g", "b"].map(|k| {
                (c.attribute(k)
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(0.)
                    .clamp(0., 1.)
                    * 65535.)
                    .round() as u16
            })
        })
        .collect();
    if !colors.is_empty() {
        let mut v = (colors.len() as u16).to_le_bytes().to_vec();
        for c in colors {
            for x in c {
                v.extend(x.to_le_bytes())
            }
        }
        prop(out, COLOR_TABLE, &v)
    }
}
fn write_element(n: roxmltree::Node, out: &mut Vec<u8>, utf8: bool, depth: usize) -> Result<()> {
    if depth > MAX_DEPTH {
        return Err("CDXML nesting is too deep".into());
    }
    let name = n.tag_name().name();
    let tag = OBJECTS.iter().find(|o| o.0 == name).map(|o| o.1);
    let id = n
        .attribute("id")
        .and_then(|v| v.parse::<u32>().ok())
        .unwrap_or(0);
    object(out, tag.unwrap_or(PRIVATE_OBJECT), id);
    if tag.is_none() {
        prop(out, PRIVATE_NAME, name.as_bytes())
    }
    if name == "CDXML" {
        tables(n, out, utf8);
        if depth == 0 {
            private(out, MARK, "2")
        }
    }
    // Document label and caption font styles are one CDXFontStyle each.
    let mut folded = vec![];
    if name == "CDXML" {
        for (t, p) in [(LABEL_STYLE, "Label"), (CAPTION_STYLE, "Caption")] {
            if let Some(v) = font_style(n, p) {
                prop(out, t, &v);
                folded.extend(["Font", "Size", "Face"].map(|k| format!("{p}{k}")))
            }
        }
    }
    for a in n.attributes() {
        let key = a.name();
        if key == "id" && a.value().parse::<u32>().is_ok() || folded.iter().any(|f| f == key) {
            continue;
        }
        let local = local_props(tag.unwrap_or(PRIVATE_OBJECT));
        let page_prop = local.iter().find(|p| p.0 == key);
        // An object tag's value has its tag type's layout (R15-2).
        if name == "objecttag" && key == "Value" {
            match encode(tag_value_type(n.attribute("TagType")), a.value(), utf8) {
                Some(v) => prop(out, 0x0d05, &v),
                None => private(out, key, a.value()),
            }
            continue;
        }
        // An implied flag that is off is written by leaving it out.
        if page_prop.or_else(|| PROPS.iter().find(|p| p.0 == key)).is_some_and(|p| matches!(p.2, Implied)) && a.value() == "no" {
            continue;
        }
        match page_prop.or_else(|| PROPS.iter().find(|p| p.0 == key)) {
            Some(&(_, t, ty)) => match encode(ty, a.value(), utf8) {
                Some(v) => prop(out, t, &v),
                None => match wrap_width(key, a.value()) {
                    Some(w) => {
                        prop(out, t, &w.to_le_bytes());
                        private(out, WRAP_EXACT, a.value())
                    }
                    None => match nearest(ty, a.value()) {
                        // The exact text first: the reader keeps the first
                        // copy of an attribute, ChemDraw reads the native one.
                        Some(v) => {
                            private(out, key, a.value());
                            prop(out, t, &v)
                        }
                        None => private(out, key, a.value()),
                    },
                },
            },
            None => private(out, key, a.value()),
        }
    }
    if name == "t" {
        if let Some(v) = styled_text(n, utf8) {
            prop(out, TEXT, &v)
        }
    }
    if name == "Property" {
        // ChemDraw writes the value even when it is empty.
        let text: String = n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
        if let Some(v) = encode(Str, &text, utf8) {
            prop(out, PROPERTY_VALUE, &v)
        }
    }
    if name == "spectrum" {
        let text: String = n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
        let v: Vec<u8> = text
            .split_whitespace()
            .flat_map(|x| x.parse::<f64>().ok().filter(|y| y.is_finite()).unwrap_or(0.).to_le_bytes())
            .collect();
        if !v.is_empty() {
            prop(out, SPECTRUM_DATA, &v)
        }
    }
    // `<represent object=… attribute=…/>` children become one property.
    let represents: Vec<roxmltree::Node> =
        n.children().filter(|c| c.has_tag_name("represent")).collect();
    if !represents.is_empty() {
        let mut v = vec![];
        let mut text = vec![];
        for r in &represents {
            let object = r.attribute("object").and_then(|x| x.parse::<u32>().ok());
            let attr = r.attribute("attribute").unwrap_or("");
            match (object, PROPS.iter().find(|p| p.0 == attr)) {
                (Some(o), Some(p)) => {
                    v.extend(o.to_le_bytes());
                    v.extend(p.1.to_le_bytes())
                }
                _ => text.push(format!(
                    "{} {}",
                    r.attribute("object").unwrap_or(""),
                    attr
                )),
            }
        }
        if !v.is_empty() {
            prop(out, REPRESENTS, &v)
        }
        if !text.is_empty() {
            private(out, "#represent", &text.join(";"))
        }
    }
    for c in n.children().filter(|c| c.is_element()) {
        match c.tag_name().name() {
            "fonttable" | "colortable" if name == "CDXML" => {}
            "s" if name == "t" => {}
            "represent" => {}
            _ => write_element(c, out, utf8, depth + 1)?,
        }
    }
    out.extend([0, 0]);
    Ok(())
}

/// Encodes a CDXML document as CDX.
pub fn from_cdxml(xml: &str) -> Result<Vec<u8>> {
    let doc = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 1_000_000,
        },
    )
    .map_err(|e| e.to_string())?;
    let root = doc.root_element();
    if !root.has_tag_name("CDXML") {
        return Err("Expected a CDXML document".into());
    }
    let utf8 = !xml.chars().all(|c| cp1252_byte(c).is_some());
    let mut out = HEADER.to_vec();
    write_element(root, &mut out, utf8, 0)?;
    Ok(out)
}

// ------------------------------------------------------------ CDX -> CDXML

struct Obj {
    tag: u16,
    id: u32,
    props: Vec<(u16, Vec<u8>)>,
    children: Vec<Obj>,
}
fn take<'a>(data: &mut &'a [u8], n: usize) -> Result<&'a [u8]> {
    let (a, b) = data.split_at_checked(n).ok_or("Truncated CDX record")?;
    *data = b;
    Ok(a)
}
fn u16_of(s: &[u8]) -> u16 {
    u16::from_le_bytes([s[0], s[1]])
}
fn read_object(src: &mut &[u8], tag: u16, depth: usize) -> Result<Obj> {
    if depth > MAX_DEPTH {
        return Err("CDX nesting is too deep".into());
    }
    let id = u32::from_le_bytes(take(src, 4)?.try_into().map_err(|_| "Bad CDX id")?);
    let mut o = Obj {
        tag,
        id,
        props: vec![],
        children: vec![],
    };
    loop {
        let t = u16_of(take(src, 2)?);
        if t == 0 {
            return Ok(o);
        }
        if t & 0x8000 != 0 {
            o.children.push(read_object(src, t, depth + 1)?);
            continue;
        }
        let mut n = u16_of(take(src, 2)?) as usize;
        if n == 0xffff {
            n = u32::from_le_bytes(take(src, 4)?.try_into().map_err(|_| "Bad CDX length")?) as usize
        }
        o.props.push((t, take(src, n)?.to_vec()))
    }
}
fn xml_name(s: &str) -> bool {
    let mut c = s.chars();
    c.next().is_some_and(|f| f.is_ascii_alphabetic() || f == '#')
        && c.all(|x| x.is_ascii_alphanumeric() || x == '_' || x == '-')
}
/// True for CDX written by Bondpaper before round 6: no mark, and private
/// properties (only Bondpaper writes them), 3D points stored reversed, or
/// arrowhead values ChemDraw's numbering cannot have.
fn legacy_bondpaper(root: &Obj) -> bool {
    if marked(root) {
        return false;
    }
    fn any(o: &Obj, f: &dyn Fn(&Obj) -> bool, depth: usize) -> bool {
        f(o) || depth < MAX_DEPTH && o.children.iter().any(|c| any(c, f, depth + 1))
    }
    let value = |o: &Obj, t: u16| o.props.iter().find(|p| p.0 == t).filter(|p| p.1.len() >= 2).map(|p| u16_of(&p.1));
    any(root, &|o| o.tag == PRIVATE_OBJECT || o.props.iter().any(|p| p.0 == PRIVATE_ATTR), 0)
        || any(root, &|o| o.tag == 0x8021 && (value(o, 0x0a2f) == Some(4) || value(o, 0x0a37) == Some(3)), 0)
        || point3_reversed(root)
}
/// True for CDX written by Bondpaper since round 6 (its private mark).
fn marked(root: &Obj) -> bool {
    root.props.iter().any(|(t, v)| *t == PRIVATE_ATTR && v.starts_with(MARK.as_bytes()))
}
/// True when the 3D points of a CDX document are stored z, y, x (Bondpaper
/// before round 6) rather than x, y, z (ChemDraw): each node's `xyz` is
/// compared with its 2D position and each arrow head with its bounding box.
fn point3_reversed(root: &Obj) -> bool {
    fn visit(o: &Obj, votes: &mut [usize; 2], seen: &mut usize) {
        if *seen > 4096 {
            return;
        }
        *seen += 1;
        let prop = |t: u16| o.props.iter().find(|p| p.0 == t).map(|p| &p.1[..]);
        let c = |b: &[u8], i| coord_at(b, i);
        let near = |a: f64, b: f64| (a - b).abs() < 0.5;
        let mut vote = |fwd: bool, rev: bool| match (fwd, rev) {
            (true, false) => votes[0] += 1,
            (false, true) => votes[1] += 1,
            _ => {}
        };
        // A flat drawing has z = 0: stored last (x, y, z) or first (z, y, x).
        for (t, v) in &o.props {
            if matches!(*t, 0x0201 | 0x0207 | 0x0208 | 0x020d | 0x020e | 0x020f) {
                if let (Some(a), Some(z)) = (c(v, 0), c(v, 2)) {
                    vote(z == 0. && a != 0., a == 0. && z != 0.)
                }
            }
        }
        if let (Some(p), Some(q)) = (prop(0x0200), prop(0x0201)) {
            if let (Some(x), Some(y), Some(q0), Some(q1), Some(q2)) = (c(p, 1), c(p, 0), c(q, 0), c(q, 1), c(q, 2)) {
                vote(near(q0, x) && near(q1, y), near(q2, x) && near(q1, y))
            }
        }
        if let (Some(r), Some(h)) = (prop(0x0204), prop(0x0207)) {
            if let (Some(top), Some(left), Some(bottom), Some(right), Some(h0), Some(h1), Some(h2)) =
                (c(r, 0), c(r, 1), c(r, 2), c(r, 3), c(h, 0), c(h, 1), c(h, 2))
            {
                let inside = |x: f64, y: f64| {
                    x >= left.min(right) - 1. && x <= left.max(right) + 1. && y >= top.min(bottom) - 1. && y <= top.max(bottom) + 1.
                };
                vote(inside(h0, h1), inside(h2, h1))
            }
        }
        for ch in &o.children {
            visit(ch, votes, seen)
        }
    }
    let mut votes = [0, 0];
    visit(root, &mut votes, &mut 0);
    votes[1] > votes[0]
}
fn find_utf8(o: &Obj) -> bool {
    o.props.iter().any(|(t, v)| {
        *t == FONT_TABLE
            && v.len() >= 4
            && (0..u16_of(&v[2..]) as usize)
                .try_fold(4usize, |at, _| {
                    let f = v.get(at..at + 6)?;
                    if u16_of(&f[2..]) == 65001 {
                        return None;
                    }
                    Some(at + 6 + u16_of(&f[4..]) as usize)
                })
                .is_none()
    })
}
fn font_table(v: &[u8], utf8: bool) -> String {
    let mut s = String::from("<fonttable>");
    if v.len() >= 4 {
        let mut at = 4;
        for _ in 0..u16_of(&v[2..]) {
            let Some(f) = v.get(at..at + 6) else { break };
            let len = u16_of(&f[4..]) as usize;
            let Some(name) = v.get(at + 6..at + 6 + len) else {
                break;
            };
            let code = u16_of(&f[2..]);
            let charset = CHARSETS.iter().find(|c| c.1 == code).map_or("Unknown", |c| c.0);
            s += &format!(
                r#"<font id="{}" charset="{charset}" name="{}"/>"#,
                u16_of(f),
                escape(&decode_text(name, utf8))
            );
            at += 6 + len
        }
    }
    s + "</fonttable>"
}
fn color_table(v: &[u8]) -> String {
    let mut s = String::from("<colortable>");
    if v.len() >= 2 {
        for c in v[2..].chunks_exact(6).take(u16_of(v) as usize) {
            s += &format!(
                r#"<color r="{}" g="{}" b="{}"/>"#,
                number(f64::from(u16_of(c)) / 65535.),
                number(f64::from(u16_of(&c[2..])) / 65535.),
                number(f64::from(u16_of(&c[4..])) / 65535.)
            )
        }
    }
    s + "</colortable>"
}
fn text_runs(v: &[u8], utf8: bool) -> Option<String> {
    let runs = u16_of(v.get(..2)?) as usize;
    let styles = v.get(2..2 + runs * 10)?;
    let text = v.get(2 + runs * 10..)?;
    // Lines are separated by a carriage return in CDX, a line feed in
    // CDXML (R12-2).
    let lines = |b: &[u8]| escape(&decode_text(b, utf8).replace("\r\n", "\n").replace('\r', "\n"));
    if runs == 0 {
        return Some(lines(text));
    }
    let mut out = String::new();
    for i in 0..runs {
        let r = &styles[i * 10..i * 10 + 10];
        let start = u16_of(r) as usize;
        let end = if i + 1 < runs {
            u16_of(&styles[(i + 1) * 10..]) as usize
        } else {
            text.len()
        };
        let piece = text.get(start..end.max(start))?;
        out += &format!(
            r#"<s font="{}" size="{}" face="{}" color="{}">{}</s>"#,
            u16_of(&r[2..]),
            number(f64::from(u16_of(&r[6..])) / 20.),
            u16_of(&r[4..]),
            u16_of(&r[8..]),
            lines(piece)
        )
    }
    Some(out)
}
fn write_xml(o: &Obj, out: &mut String, utf8: bool) {
    let name = match OBJECTS.iter().find(|x| x.1 == o.tag) {
        Some(x) => x.0.to_string(),
        None if o.tag == PRIVATE_OBJECT => {
            match o.props.iter().find(|p| p.0 == PRIVATE_NAME) {
                Some((_, v)) => match std::str::from_utf8(v) {
                    Ok(s) if xml_name(s) && !s.starts_with('#') => s.to_string(),
                    _ => return,
                },
                None => return,
            }
        }
        None => return,
    };
    let mut attrs: Vec<(String, String)> = vec![];
    // ChemDraw's CDXML has no id on the document or its properties list.
    if o.tag != 0x8000 && !(o.tag == DOC_PROPERTIES && o.id == 0) {
        attrs.push(("id".into(), o.id.to_string()))
    }
    let mut inner = String::new();
    let add = |attrs: &mut Vec<(String, String)>, k: String, v: String| {
        if !attrs.iter().any(|a| a.0 == k) {
            attrs.push((k, v))
        }
    };
    for (t, v) in &o.props {
        match *t {
            PRIVATE_NAME => {}
            PRIVATE_ATTR => {
                if let Some(i) = v.iter().position(|&b| b == 0) {
                    let k = String::from_utf8_lossy(&v[..i]).into_owned();
                    let val = String::from_utf8_lossy(&v[i + 1..]).into_owned();
                    if k == "#represent" {
                        for r in val.split(';') {
                            if let Some((obj, attr)) = r.split_once(' ') {
                                inner += &format!(
                                    r#"<represent object="{}" attribute="{}"/>"#,
                                    escape(obj),
                                    escape(attr)
                                )
                            }
                        }
                    } else if xml_name(&k) && !k.starts_with('#') {
                        add(&mut attrs, k, val)
                    }
                }
            }
            // ChemDraw 23 stores each text twice: in the font's character
            // set and as UTF-8 (R12-2); the UTF-8 copy keeps every character.
            TEXT if o.props.iter().any(|p| p.0 == UTF8_TEXT) => {}
            TEXT => {
                if let Some(s) = text_runs(v, utf8) {
                    inner = s + &inner
                }
            }
            UTF8_TEXT => {
                if let Some(s) = text_runs(v, true) {
                    inner = s + &inner
                }
            }
            PROPERTY_VALUE if o.tag == DOC_PROPERTY => {
                if let Some(val) = decode(Str, v, utf8) {
                    inner += &escape(&val)
                }
            }
            SPECTRUM_DATA if o.tag == 0x8010 => {
                let ys: Vec<String> = v
                    .chunks_exact(8)
                    .map(|c| format!("{}", f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])))
                    .collect();
                inner += &ys.join(" ")
            }
            REPRESENTS => {
                for r in v.chunks_exact(6) {
                    let id = u32::from_le_bytes([r[0], r[1], r[2], r[3]]);
                    if let Some(p) = PROPS.iter().find(|p| p.1 == u16_of(&r[4..])) {
                        inner += &format!(r#"<represent object="{id}" attribute="{}"/>"#, p.0)
                    }
                }
            }
            // An object tag's value in its tag type's layout (R15-2).
            0x0d05 if o.tag == 0x8011 => {
                let ty = o.props.iter().find(|p| p.0 == 0x0d00).and_then(|p| p.1.get(..2)).map(|b| u16_of(b) as i32).and_then(|c| value_name(TAG_TYPE, c));
                if let Some(val) = decode(tag_value_type(ty), v, utf8) {
                    add(&mut attrs, "Value".into(), val)
                }
            }
            FONT_TABLE if o.tag == 0x8000 => inner = font_table(v, utf8) + &inner,
            COLOR_TABLE if o.tag == 0x8000 => inner += &color_table(v),
            LABEL_STYLE | CAPTION_STYLE if v.len() >= 6 => {
                let p = if *t == LABEL_STYLE { "Label" } else { "Caption" };
                add(&mut attrs, format!("{p}Font"), u16_of(v).to_string());
                add(&mut attrs, format!("{p}Face"), u16_of(&v[2..]).to_string());
                add(
                    &mut attrs,
                    format!("{p}Size"),
                    number(f64::from(u16_of(&v[4..])) / 20.),
                );
            }
            _ => {
                let legacy = LEGACY.with(|c| c.get());
                let page = local_props(o.tag);
                let table = if legacy { LEGACY_PROPS.iter().chain(PROPS) } else { page.iter().chain(PROPS) };
                if let Some(&(k, _, ty)) = table.into_iter().find(|p| p.1 == *t) {
                    if let Some(val) = decode(ty, v, utf8) {
                        // ChemDraw's CDXML leaves out a text's own line
                        // height of 0 (R12-2); Bondpaper's CDX means "variable".
                        if !(k == "LineHeight" && val == "variable" && !OURS.with(|c| c.get())) {
                            add(&mut attrs, k.into(), val)
                        }
                    }
                }
            }
        }
    }
    *out += &format!("<{name}");
    for (k, v) in attrs {
        *out += &format!(r#" {k}="{}""#, escape(&v))
    }
    *out += ">";
    *out += &inner;
    for c in &o.children {
        write_xml(c, out, utf8)
    }
    *out += &format!("</{name}>");
}

/// Number of objects in a CDX document that have no CDXML name (decoding
/// drops them with their children); 0 for unreadable data.
pub fn unknown_objects(data: &[u8]) -> usize {
    fn count(o: &Obj) -> usize {
        let named = OBJECTS.iter().any(|x| x.1 == o.tag)
            || o.tag == PRIVATE_OBJECT
                && o.props.iter().any(|p| {
                    p.0 == PRIVATE_NAME && std::str::from_utf8(&p.1).is_ok_and(|s| xml_name(s) && !s.starts_with('#'))
                });
        if named {
            o.children.iter().map(count).sum()
        } else {
            1
        }
    }
    let Ok(body) = body(data) else { return 0 };
    let mut src = &body[..];
    let Ok(t) = take(&mut src, 2).map(u16_of) else { return 0 };
    read_object(&mut src, t, 0).map_or(0, |root| count(&root))
}

/// The objects and properties of a CDX document that decoding leaves out,
/// by (object tag, property tag) with how often (R12-2): objects without a
/// CDXML name as (tag, 0), properties without a decoding for their object,
/// and values the decoding rejects. Empty for unreadable data.
pub fn unknown_tags(data: &[u8]) -> std::collections::BTreeMap<(u16, u16), usize> {
    let mut out = std::collections::BTreeMap::new();
    let Ok(body) = body(data) else { return out };
    let mut src = &body[..];
    let Ok(t) = take(&mut src, 2).map(u16_of) else { return out };
    let Ok(root) = read_object(&mut src, t, 0) else { return out };
    let utf8 = find_utf8(&root);
    LEGACY.with(|c| c.set(legacy_bondpaper(&root)));
    fn visit(o: &Obj, utf8: bool, out: &mut std::collections::BTreeMap<(u16, u16), usize>) {
        if !OBJECTS.iter().any(|x| x.1 == o.tag) && o.tag != PRIVATE_OBJECT {
            *out.entry((o.tag, 0)).or_default() += 1;
            return;
        }
        for (t, v) in &o.props {
            if !decodes(o, *t, v, utf8) {
                *out.entry((o.tag, *t)).or_default() += 1
            }
        }
        for c in &o.children {
            visit(c, utf8, out)
        }
    }
    visit(&root, utf8, &mut out);
    LEGACY.with(|c| c.set(false));
    out
}

/// Properties ChemDraw writes that are not part of the drawing, as (object
/// tag or 0 for any, property tag, reason) (R12-2). They are neither read
/// nor reported.
pub const IGNORED_PROPS: &[(u16, u16, &str)] = &[
    (0x8005, 0x0603, "a double bond's automatic position (0 to 2): ChemDraw's CDXML leaves it out and Bondpaper places the bond itself; the user positions (0x100 up) are read"),
    (0x8004, 0x0437, "CIP descriptors 7 to 12, which have no CDXML name; ChemDraw recomputes them"),
    (0x8008, 0x0a37, "FillType 3 (None and Solid at once) on 9 curves of one template"),
    (0x8000, 0x0828, "AminoAcidTermini 19 in one template, a value the CDX specification does not name"),
];

/// What a CDX document holds that Bondpaper does not read, as "2 unknown
/// CDX objects, 5 unknown CDX properties", or `None` (R12-2: the open and
/// paste status and the Save question).
pub fn unread_note(data: &[u8]) -> Option<String> {
    let objects = unknown_objects(data);
    let mut props = 0;
    for ((o, t), n) in unknown_tags(data) {
        if t != 0 && !IGNORED_PROPS.iter().any(|i| (i.0 == 0 || i.0 == o) && i.1 == t) {
            props += n
        }
    }
    let list: Vec<String> = [(objects, "objects"), (props, "properties")].iter().filter(|x| x.0 > 0).map(|(n, what)| format!("{n} unknown CDX {what}")).collect();
    (!list.is_empty()).then(|| list.join(", "))
}

/// Whether `write_xml` turns property `t` of `o` into CDXML.
fn decodes(o: &Obj, t: u16, v: &[u8], utf8: bool) -> bool {
    match t {
        PRIVATE_NAME | PRIVATE_ATTR | TEXT | UTF8_TEXT | REPRESENTS => true,
        FONT_TABLE | COLOR_TABLE => o.tag == 0x8000,
        LABEL_STYLE | CAPTION_STYLE => v.len() >= 6,
        PROPERTY_VALUE if o.tag == DOC_PROPERTY => decode(Str, v, utf8).is_some(),
        SPECTRUM_DATA if o.tag == 0x8010 => true,
        // An object tag's value has its tag type's layout, as `write_xml`
        // reads it (R15-2); by the global `Value` alone a String tag's
        // value counted as unread (verify-15: Bondpaper's own biopolymer
        // CDX said "1 unknown CDX properties" when it was opened).
        0x0d05 if o.tag == 0x8011 => {
            let ty = o.props.iter().find(|p| p.0 == 0x0d00).and_then(|p| p.1.get(..2)).map(|b| u16_of(b) as i32).and_then(|c| value_name(TAG_TYPE, c));
            decode(tag_value_type(ty), v, utf8).is_some()
        }
        _ => {
            let page = local_props(o.tag);
            let legacy = LEGACY.with(|c| c.get());
            let found = if legacy { LEGACY_PROPS.iter().chain(PROPS).find(|p| p.1 == t) } else { page.iter().chain(PROPS).find(|p| p.1 == t) };
            found.is_some_and(|&(_, _, ty)| decode(ty, v, utf8).is_some())
        }
    }
}

/// Decodes a CDX document to CDXML text.
pub fn to_cdxml(data: &[u8]) -> Result<String> {
    let body = body(data)?;
    let mut src = &body[..];
    let t = u16_of(take(&mut src, 2)?);
    if t != 0x8000 {
        return Err("Expected a CDX document object".into());
    }
    let root = read_object(&mut src, t, 0)?;
    // Trailing bytes after the document object (some writers pad) are ignored.
    let utf8 = find_utf8(&root);
    let mut out = String::from(r#"<?xml version="1.0" encoding="UTF-8"?>"#);
    // Bondpaper before round 6 wrote 3D points reversed and numbered
    // arrowheads its own way.
    LEGACY.with(|c| c.set(legacy_bondpaper(&root)));
    OURS.with(|c| c.set(marked(&root)));
    write_xml(&root, &mut out, utf8);
    LEGACY.with(|c| c.set(false));
    OURS.with(|c| c.set(false));
    Ok(out)
}

impl Doc {
    pub fn from_cdx(data: &[u8]) -> Result<Self> {
        Self::parse(&to_cdxml(data)?, "cdxml")
    }
    /// The whole drawing as CDX (the CDXML object tree in binary form).
    pub fn to_cdx(&self) -> Result<Vec<u8>> {
        // Atom maps travel as reaction-step maps (R7-1).
        from_cdxml(&self.cdxml())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_round_trip() {
        for (ty, s) in [
            (Point, "12.5 -3.25"),
            (Point3, "1 2 3"),
            (Rect, "0 1 20.5 30"),
            (Points, "1 2 3 4 5 6"),
            (Coord, "14.4"),
            (I8, "-3"),
            (Tenths, "18"),
            (Bool, "no"),
            (I16List, "7 8"),
            (Enum16(NODE_TYPES), "Nickname"),
            (Bits16(ORDERS), "1 2 1.5"),
            (Bits16(LINE), "Dashed Bold"),
            (Enum8(JUSTIFY), "Right"),
        ] {
            let b = encode(ty, s, false).unwrap();
            let back = decode(ty, &b, false).unwrap();
            assert_eq!(
                nums(&back).unwrap_or_default(),
                nums(s).unwrap_or_default(),
                "{s} -> {back}"
            );
            if nums(s).is_none() {
                let mut a: Vec<&str> = back.split(' ').collect();
                let mut e: Vec<&str> = s.split(' ').collect();
                a.sort();
                e.sort();
                assert_eq!(a, e)
            }
        }
        assert!(encode(Bits16(ORDERS), "7", false).is_none());
        assert_eq!(decode_text(&encode_text("€ é —", false), false), "€ é —");
    }

    #[test]
    fn private_attributes_and_text_survive() {
        let xml = r#"<CDXML BondLength="14.4" LabelFont="3" LabelSize="10" Odd="x y"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><colortable><color r="1" g="0" b="0"/></colortable><page id="1"><t id="5" p="1 2" Justification="Center"><s font="3" size="10" face="1" color="2">Hé</s><s font="3" size="7" face="32" color="2">2</s></t><graphic id="6" GraphicType="Symbol" SymbolType="CirclePlus" BoundingBox="1 1 1 1"><represent object="7" attribute="Charge"/></graphic></page></CDXML>"#;
        let back = to_cdxml(&from_cdxml(xml).unwrap()).unwrap();
        let a = roxmltree::Document::parse(&back).unwrap();
        let r = a.root_element();
        assert_eq!(r.attribute("BondLength"), Some("14.4"));
        assert_eq!(r.attribute("LabelSize"), Some("10"));
        assert_eq!(r.attribute("Odd"), Some("x y"));
        let t = r.descendants().find(|n| n.has_tag_name("t")).unwrap();
        assert_eq!(t.attribute("Justification"), Some("Center"));
        let runs: Vec<_> = t.children().filter(|c| c.has_tag_name("s")).collect();
        assert_eq!(runs.len(), 2);
        assert_eq!(runs[0].text(), Some("Hé"));
        assert_eq!(runs[1].attribute("size"), Some("7"));
        let rep = r.descendants().find(|n| n.has_tag_name("represent")).unwrap();
        assert_eq!(rep.attribute("object"), Some("7"));
        assert_eq!(rep.attribute("attribute"), Some("Charge"));
        assert!(back.contains(r#"<color r="1" g="0" b="0"/>"#));
        // Text outside Windows-1252 switches the strings to UTF-8.
        let xml = r#"<CDXML><page id="1"><t id="2" p="0 0"><s font="3" size="10" face="0" color="0">α→β</s></t></page></CDXML>"#;
        let back = to_cdxml(&from_cdxml(xml).unwrap()).unwrap();
        assert!(back.contains("α→β"), "{back}");
    }

    #[test]
    fn malformed_input_errors_without_panicking() {
        let d = Doc::from_smiles("c1ccccc1O").unwrap();
        let bytes = d.to_cdx().unwrap();
        for i in 0..bytes.len() {
            let _ = Doc::from_cdx(&bytes[..i]);
        }
        let mut deep = HEADER.to_vec();
        object(&mut deep, 0x8000, 0);
        for _ in 0..200 {
            object(&mut deep, 0x8002, 1)
        }
        assert!(Doc::from_cdx(&deep).is_err());
    }
}
