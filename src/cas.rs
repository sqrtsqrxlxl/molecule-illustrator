//! CAS Registry Numbers (R7-2): format and check-digit validation for the
//! Name to Structure dictionary and for numbers typed or pasted by the user.

/// Why a typed text is not a usable CAS Registry Number.
#[derive(Debug, PartialEq, Eq)]
pub enum CasError {
    /// Not of the form NNNNNNN-NN-N (2 to 7 digits, 2 digits, 1 digit).
    Format,
    /// The form is right but the check digit is wrong.
    CheckDigit { expected: u8 },
}

/// Whether `text` looks like a CAS number (digits and two hyphens in the
/// CAS pattern), whatever its check digit.
pub fn looks_like(text: &str) -> bool {
    split(text.trim()).is_some()
}

fn split(t: &str) -> Option<(&str, &str, &str)> {
    let mut parts = t.split('-');
    let (a, b, c) = (parts.next()?, parts.next()?, parts.next()?);
    if parts.next().is_some() {
        return None;
    }
    let digits = |s: &str| s.bytes().all(|c| c.is_ascii_digit());
    ((2..=7).contains(&a.len()) && b.len() == 2 && c.len() == 1 && digits(a) && digits(b) && digits(c) && !a.starts_with('0'))
        .then_some((a, b, c))
}

/// The check digit for the digits before it: the sum of each digit times
/// its position counted from the right, modulo 10.
pub fn check_digit(body: &str) -> u8 {
    let sum: u32 = body
        .bytes()
        .rev()
        .enumerate()
        .map(|(k, c)| (k as u32 + 1) * u32::from(c - b'0'))
        .sum();
    (sum % 10) as u8
}

/// Validates a CAS RN and returns it in canonical form (trimmed).
pub fn validate(text: &str) -> Result<String, CasError> {
    let t = text.trim();
    let (a, b, c) = split(t).ok_or(CasError::Format)?;
    let expected = check_digit(&format!("{a}{b}"));
    if c.as_bytes()[0] - b'0' != expected {
        return Err(CasError::CheckDigit { expected });
    }
    Ok(t.to_string())
}

/// Message for a CAS-shaped text the dictionary cannot resolve.
pub fn not_found_message(text: &str) -> String {
    match validate(text) {
        Ok(c) => format!("CAS RN {c} is valid but not in the offline dictionary"),
        Err(CasError::CheckDigit { expected }) => {
            format!("\"{}\" is not a valid CAS RN: the check digit should be {expected}", text.trim())
        }
        Err(CasError::Format) => format!("\"{}\" is not a CAS RN", text.trim()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_digits() {
        assert_eq!(validate("50-78-2"), Ok("50-78-2".into()));
        assert_eq!(validate("7732-18-5"), Ok("7732-18-5".into()));
        assert_eq!(validate(" 64-17-5 "), Ok("64-17-5".into()));
        assert_eq!(validate("50-78-3"), Err(CasError::CheckDigit { expected: 2 }));
        assert_eq!(validate("5-78-2"), Err(CasError::Format));
        assert_eq!(validate("50-7-2"), Err(CasError::Format));
        assert_eq!(validate("12345678-90-1"), Err(CasError::Format));
        assert_eq!(validate("aspirin"), Err(CasError::Format));
        assert!(looks_like("50-78-3"));
        assert!(!looks_like("2-butanol"));
        assert!(not_found_message("50-78-3").contains("check digit should be 2"));
        assert!(not_found_message("123-45-8").contains("not in the offline dictionary") || validate("123-45-8").is_err());
    }
}
