//! Two-node spring element matrices, adapted from PyNite `Spring3D.py` (`ke`, `T`; MIT, see the
//! notice in `lib.rs`).

#![allow(clippy::needless_range_loop)] // fixed 12x12 matrices: index loops read best

use crate::error::StructError;
use crate::member::{Mat12, MemberGeom, default_axes};

/// Local stiffness: `±k` in the axial positions only.
pub(crate) fn spring_k(k: f64) -> Mat12 {
    let mut m = [[0.0; 12]; 12];
    m[0][0] = k;
    m[0][6] = -k;
    m[6][0] = -k;
    m[6][6] = k;
    m
}

/// Axes by PyNite's rule (same as an unrotated member).
pub(crate) fn spring_geom(xi: [f64; 3], xj: [f64; 3]) -> Result<MemberGeom, StructError> {
    let t = default_axes(xi, xj)?;
    let d = [xj[0] - xi[0], xj[1] - xi[1], xj[2] - xi[2]];
    Ok(MemberGeom { len: (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt(), t })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spring_matrix() {
        let k = spring_k(5.0);
        for r in 0..12 {
            for c in 0..12 {
                let want = match (r, c) {
                    (0, 0) | (6, 6) => 5.0,
                    (0, 6) | (6, 0) => -5.0,
                    _ => 0.0,
                };
                assert_eq!(k[r][c], want);
            }
        }
        let g = spring_geom([0.0; 3], [0.0, 3.0, 4.0]).unwrap();
        assert_eq!(g.len, 5.0);
    }
}
