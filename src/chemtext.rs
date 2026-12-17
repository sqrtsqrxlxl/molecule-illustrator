//! Text details of ChemDraw documents (R8-T): the Symbol font, style words
//! in font names, the Formula face and the baseline of a text object.
//!
//! ChemDraw stores a text object's `p` on the baseline of its first line and
//! keeps each run's font. Bondpaper's captions are anchored at the vertical
//! centre of their first line; `BASE` converts between the two.

/// Distance from the vertical centre of a line of text to its baseline, as
/// a fraction of the font size (Arial: ascent 0.905, descent 0.212, line gap
/// 0.033 of the em; the painted line box is centred on the anchor).
pub const BASE: f32 = 0.33;

/// Automatic line pitch as a multiple of the font size (Arial's ascent,
/// descent and line gap; ChemDraw's `LineHeight="auto"`).
pub const AUTO_PITCH: f32 = 1.15;
/// Baseline-to-baseline distance of a stacked atom label ("N" over "H"),
/// in ems: 0.83 in 340 of 380 two-line stacked labels of the installed
/// ChemDraw documents (`BoundingBox` against `p`), against 1.15 for captions
/// (R9-V).
pub const LABEL_PITCH: f32 = 0.83;

/// The character a Symbol-font code stands for (Adobe Symbol encoding).
/// Characters outside the encoding, and text already in Unicode Greek, are
/// returned unchanged. Codes in the private-use page U+F020–U+F0FF (how
/// Windows passes symbol fonts) are read as their low byte.
pub fn from_symbol(c: char) -> char {
    let u = c as u32;
    let b = if (0xf020..=0xf0ff).contains(&u) { u - 0xf000 } else { u };
    match b {
        0x22 => '∀',
        0x24 => '∃',
        0x27 => '∋',
        0x2a => '∗',
        0x2d => '−',
        0x40 => '≅',
        0x41 => 'Α',
        0x42 => 'Β',
        0x43 => 'Χ',
        0x44 => 'Δ',
        0x45 => 'Ε',
        0x46 => 'Φ',
        0x47 => 'Γ',
        0x48 => 'Η',
        0x49 => 'Ι',
        0x4a => 'ϑ',
        0x4b => 'Κ',
        0x4c => 'Λ',
        0x4d => 'Μ',
        0x4e => 'Ν',
        0x4f => 'Ο',
        0x50 => 'Π',
        0x51 => 'Θ',
        0x52 => 'Ρ',
        0x53 => 'Σ',
        0x54 => 'Τ',
        0x55 => 'Υ',
        0x56 => 'ς',
        0x57 => 'Ω',
        0x58 => 'Ξ',
        0x59 => 'Ψ',
        0x5a => 'Ζ',
        0x5c => '∴',
        0x5e => '⊥',
        0x60 => '‾',
        0x61 => 'α',
        0x62 => 'β',
        0x63 => 'χ',
        0x64 => 'δ',
        0x65 => 'ε',
        0x66 => 'φ',
        0x67 => 'γ',
        0x68 => 'η',
        0x69 => 'ι',
        0x6a => 'ϕ',
        0x6b => 'κ',
        0x6c => 'λ',
        0x6d => 'μ',
        0x6e => 'ν',
        0x6f => 'ο',
        0x70 => 'π',
        0x71 => 'θ',
        0x72 => 'ρ',
        0x73 => 'σ',
        0x74 => 'τ',
        0x75 => 'υ',
        0x76 => 'ϖ',
        0x77 => 'ω',
        0x78 => 'ξ',
        0x79 => 'ψ',
        0x7a => 'ζ',
        0x7e => '∼',
        0xa1 => 'ϒ',
        0xa2 => '′',
        0xa3 => '≤',
        0xa4 => '⁄',
        0xa5 => '∞',
        0xa6 => 'ƒ',
        0xa7 => '♣',
        0xa8 => '♦',
        0xa9 => '♥',
        0xaa => '♠',
        0xab => '↔',
        0xac => '←',
        0xad => '↑',
        0xae => '→',
        0xaf => '↓',
        0xb0 => '°',
        0xb1 => '±',
        0xb2 => '″',
        0xb3 => '≥',
        0xb4 => '×',
        0xb5 => '∝',
        0xb6 => '∂',
        0xb7 => '•',
        0xb8 => '÷',
        0xb9 => '≠',
        0xba => '≡',
        0xbb => '≈',
        0xbc => '…',
        0xbf => '↵',
        0xc0 => 'ℵ',
        0xc1 => 'ℑ',
        0xc2 => 'ℜ',
        0xc3 => '℘',
        0xc4 => '⊗',
        0xc5 => '⊕',
        0xc6 => '∅',
        0xc7 => '∩',
        0xc8 => '∪',
        0xc9 => '⊃',
        0xca => '⊇',
        0xcb => '⊄',
        0xcc => '⊂',
        0xcd => '⊆',
        0xce => '∈',
        0xcf => '∉',
        0xd0 => '∠',
        0xd1 => '∇',
        0xd2 | 0xe2 => '®',
        0xd3 | 0xe3 => '©',
        0xd4 | 0xe4 => '™',
        0xd5 => '∏',
        0xd6 => '√',
        0xd7 => '⋅',
        0xd8 => '¬',
        0xd9 => '∧',
        0xda => '∨',
        0xdb => '⇔',
        0xdc => '⇐',
        0xdd => '⇑',
        0xde => '⇒',
        0xdf => '⇓',
        0xe0 => '◊',
        0xe1 => '〈',
        0xe5 => '∑',
        0xf1 => '〉',
        0xf2 => '∫',
        _ if b < 0x80 => char::from_u32(b).unwrap_or(c),
        _ => c,
    }
}

/// True for the Symbol typeface (any case).
pub fn is_symbol(font: &str) -> bool {
    font.trim().eq_ignore_ascii_case("symbol")
}

/// Family and style of a font-table name: ChemDraw documents name faces
/// such as "Arial Bold" or "Arial Bold Italic"; the family is "Arial" and
/// the style words become face bits (1 bold, 2 italic).
pub fn family_and_style(name: &str) -> (String, u8) {
    let mut words: Vec<&str> = name.split_whitespace().collect();
    let mut bits = 0;
    while words.len() > 1 {
        match words.last().map(|w| w.to_ascii_lowercase()).as_deref() {
            Some("bold") => bits |= 1,
            Some("italic" | "oblique") => bits |= 2,
            _ => break,
        }
        words.pop();
    }
    (words.join(" "), bits)
}

const SUB: u8 = 32;
const SUP: u8 = 64;

/// Script bits ChemDraw's Formula face gives each character of `text`:
/// a digit is lowered when it follows a letter, a closing bracket or a
/// lowered digit (so "2. H2O2" keeps its leading 2), and a plus or minus
/// sign is raised when it follows a letter, digit or closing bracket and
/// ends a formula (so "H3O+" and "2e-" raise, "CH3-H" and "(-)" do not).
/// `before` is the character preceding `text` (a previous run).
pub fn formula_scripts(text: &str, before: Option<char>) -> Vec<u8> {
    let chars: Vec<char> = text.chars().collect();
    let mut out = Vec::with_capacity(chars.len());
    let mut prev = before;
    let mut prev_sub = false;
    for (k, &c) in chars.iter().enumerate() {
        let next = chars.get(k + 1).copied();
        let bit = if c.is_ascii_digit() {
            let after_formula = prev.is_some_and(|p| p.is_alphabetic() || matches!(p, ')' | ']' | '}' | '\'' | '"' | '′' | '″'));
            if after_formula || prev_sub && prev.is_some_and(|p| p.is_ascii_digit()) {
                SUB
            } else {
                0
            }
        } else if matches!(c, '+' | '-' | '−') {
            let after = prev.is_some_and(|p| p.is_alphanumeric() || matches!(p, ')' | ']' | '}' | '+' | '-' | '−'));
            let ends = next.is_none_or(|n| n.is_whitespace() || matches!(n, ',' | ';' | ')' | ']' | '}' | '+' | '-' | '−' | '/' | '.'));
            if after && ends {
                SUP
            } else {
                0
            }
        } else {
            0
        };
        prev_sub = bit == SUB;
        out.push(bit);
        prev = Some(c)
    }
    out
}

/// Line breaks of a wrapped line: the char indices where each new line
/// starts, given each character's advance and the width. A line breaks
/// after the last space or hyphen that fits; a run of text with neither is
/// broken before the character that does not fit. Spaces at a line end
/// hang past the width.
pub fn wrap_points(chars: &[char], advance: &[f32], width: f32) -> Vec<usize> {
    let mut starts = vec![];
    let mut start = 0;
    let mut x = 0.;
    let mut last_break: Option<usize> = None;
    let mut k = 0;
    while k < chars.len() {
        let c = chars[k];
        if c == ' ' {
            x += advance[k];
            last_break = Some(k + 1);
            k += 1;
            continue;
        }
        if x + advance[k] > width && k > start {
            let at = last_break.filter(|&b| b > start).unwrap_or(k);
            starts.push(at);
            start = at;
            x = 0.;
            last_break = None;
            k = at;
            continue;
        }
        x += advance[k];
        if matches!(c, '-' | '‐' | '–') {
            last_break = Some(k + 1)
        }
        k += 1;
    }
    starts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbol_letters_become_greek() {
        let s: String = "a-D-b".chars().map(from_symbol).collect();
        assert_eq!(s, "α−Δ−β");
        assert_eq!(from_symbol('\u{f061}'), 'α');
        assert_eq!(from_symbol('α'), 'α');
        assert_eq!(from_symbol('°'), '°');
        assert_eq!(from_symbol('\u{b1}'), '±');
    }

    #[test]
    fn style_words_leave_the_family() {
        assert_eq!(family_and_style("Arial Bold"), ("Arial".into(), 1));
        assert_eq!(family_and_style("Arial Bold Italic"), ("Arial".into(), 3));
        assert_eq!(family_and_style("Times New Roman"), ("Times New Roman".into(), 0));
        assert_eq!(family_and_style("Bold"), ("Bold".into(), 0));
    }

    fn marks(s: &str) -> String {
        formula_scripts(s, None)
            .iter()
            .zip(s.chars())
            .map(|(b, c)| match *b {
                SUB => '_',
                SUP => '^',
                _ => c,
            })
            .collect()
    }

    #[test]
    fn formula_face_lowers_and_raises_in_context() {
        assert_eq!(marks("2. H2O2, NaOH"), "2. H_O_, NaOH");
        assert_eq!(marks("1. O3"), "1. O_");
        assert_eq!(marks("H3O+"), "H_O^");
        assert_eq!(marks("2e-"), "2e^");
        assert_eq!(marks("CH3-H"), "CH_-H");
        assert_eq!(marks("(-CO2H, -CS2H)"), "(-CO_H, -CS_H)");
        assert_eq!(marks("BH3 (1eq)"), "BH_ (1eq)");
        assert_eq!(marks("Pd(OAc)2"), "Pd(OAc)_");
        assert_eq!(marks("C12H22"), "C__H__");
        assert_eq!(marks("(+)"), "(+)");
        assert_eq!(marks("PR'3"), "PR'_");
    }

    #[test]
    fn wrapping_breaks_at_spaces_then_hyphens_then_characters() {
        let text: Vec<char> = "ab cd ef".chars().collect();
        let adv = vec![1.; text.len()];
        // "ab cd" is 5 wide; "ab cd ef" needs 8.
        assert_eq!(wrap_points(&text, &adv, 5.), vec![6]);
        assert_eq!(wrap_points(&text, &adv, 2.), vec![3, 6]);
        let text: Vec<char> = "abc-defgh".chars().collect();
        let adv = vec![1.; text.len()];
        assert_eq!(wrap_points(&text, &adv, 6.), vec![4]);
        let text: Vec<char> = "abcdefgh".chars().collect();
        let adv = vec![1.; text.len()];
        assert_eq!(wrap_points(&text, &adv, 3.), vec![3, 6]);
        assert!(wrap_points(&text, &adv, 100.).is_empty());
    }
}
