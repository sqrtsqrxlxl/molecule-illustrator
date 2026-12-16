//! Lane geometry shared by TLC plates and gels (R5-6): picking the lane
//! nearest a point once lanes can be shifted, and clamping a shift so the
//! lane stays on its plate.

/// Index of the centre in `centres` nearest to `x` (0 when there is none).
pub fn nearest(centres: impl Iterator<Item = f32>, x: f32) -> usize {
    let mut best = (0, f32::INFINITY);
    for (i, c) in centres.enumerate() {
        let d = (c - x).abs();
        if d < best.1 {
            best = (i, d)
        }
    }
    best.0
}

/// New shift of a lane whose evenly spaced centre is `even` and whose
/// current shift is `offset`, after moving it by `dx`: the centre stays at
/// least 2 units inside `lo..hi`. Rounded to 0.01 units.
pub fn shifted(offset: f32, dx: f32, even: f32, lo: f32, hi: f32) -> f32 {
    if !(dx.is_finite() && offset.is_finite()) || hi - lo < 4. {
        return offset;
    }
    let centre = (even + offset + dx).clamp(lo + 2., hi - 2.);
    ((centre - even) * 100.).round() / 100.
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nearest_and_clamped_shift() {
        assert_eq!(nearest([10., 50., 90.].into_iter(), 60.), 1);
        assert_eq!(nearest([10., 50., 90.].into_iter(), -1e4), 0);
        assert_eq!(nearest(std::iter::empty(), 3.), 0);
        assert_eq!(shifted(0., 15., 50., 0., 100.), 15.);
        // The centre never leaves the plate.
        assert_eq!(shifted(0., 500., 50., 0., 100.), 48.);
        assert_eq!(shifted(5., f32::NAN, 50., 0., 100.), 5.);
    }
}
