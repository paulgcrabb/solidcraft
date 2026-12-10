//! Frame member element matrices, adapted from PyNite `Member3D.py` (`ke`, `_ke_unc`, `_partition`,
//! `T`; MIT, see the notice in `lib.rs`).
//!
//! Local axes, signs and the release condensation follow PyNite. New code: rigid end offsets
//! (spec G3) and the `local_y` override.

#![allow(clippy::needless_range_loop)] // fixed 12x12 matrices: index loops read best

use crate::error::StructError;
use crate::fer::{MemberLoads, member_fer};
use crate::model::{Combo, Member, Model, Section};

pub(crate) type Mat12 = [[f64; 12]; 12];

#[derive(Clone, Debug)]
pub(crate) struct MemberGeom {
    /// Flexible length (between the offset ends).
    pub len: f64,
    /// Rows = local x, y, z in global axes.
    pub t: [[f64; 3]; 3],
}

/// Spec G2: every element type sits behind this; the assembler does not know which matrices exist.
pub(crate) trait Element {
    /// Model node indices (2 for members and springs, 4 for quads).
    fn nodes(&self) -> &[usize];
    /// (6·nodes)² row-major, global axes.
    fn k_global(&self) -> Vec<f64>;
    /// Fixed-end reactions for the combination, global axes at the nodes, length 6·nodes. Includes the
    /// rigid-offset transfer (the same `A` as `global_k`). Springs carry no loads.
    fn fer_global(&self, model: &Model, combo: &Combo) -> Result<Vec<f64>, StructError>;
    /// What a member piece needs to report its forces; `None` for other elements.
    fn member(&self) -> Option<&MemberFer> {
        None
    }
}

/// What a member needs to turn its loads into node forces.
pub(crate) struct MemberFer {
    pub loads: MemberLoads,
    pub geom: MemberGeom,
    pub releases: [bool; 12],
    pub offset_i: [f64; 3],
    pub offset_j: [f64; 3],
    /// Global geometric stiffness at the nodes for a unit axial force (tension positive), as
    /// `global_k` places `local_kg`; a piece's P-Delta matrix is this times its axial force.
    pub kg_unit: Mat12,
}

/// A member or spring with its computed global 12×12.
pub(crate) struct TwoNode {
    pub nodes: [usize; 2],
    pub k: Mat12,
    /// `None` for springs.
    pub member: Option<MemberFer>,
}

impl Element for TwoNode {
    fn nodes(&self) -> &[usize] {
        &self.nodes
    }
    fn k_global(&self) -> Vec<f64> {
        self.k.iter().flatten().copied().collect()
    }
    fn member(&self) -> Option<&MemberFer> {
        self.member.as_ref()
    }
    fn fer_global(&self, _model: &Model, combo: &Combo) -> Result<Vec<f64>, StructError> {
        let Some(m) = &self.member else {
            return Ok(vec![0.0; 12]);
        };
        let local = member_fer(&m.loads, &m.geom, &m.releases, combo)?;
        // Local to global at the member ends: Tᵀ per 3-DOF group, then A moves the force to the node.
        let mut g = [0.0; 12];
        for r in 0..12 {
            let (b, c) = (r / 3 * 3, r % 3);
            g[r] = (0..3).map(|q| m.geom.t[q][c] * local[b + q]).sum();
        }
        for (end, o) in [m.offset_i, m.offset_j].iter().enumerate() {
            let b = end * 6;
            let f = [g[b], g[b + 1], g[b + 2]];
            let c = cross(*o, f);
            for q in 0..3 {
                g[b + 3 + q] += c[q];
            }
        }
        Ok(g.to_vec())
    }
}

fn invalid<T>(what: &str) -> Result<T, StructError> {
    Err(StructError::Invalid { what: what.to_string() })
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    (n.is_finite() && n > 0.0).then(|| scale(a, 1.0 / n))
}
/// Python's `math.isclose` with its defaults (rel_tol 1e-9, abs_tol 0).
fn isclose(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

/// PyNite's default local axes (`Member3D.T`, `Spring3D.T`) for a member from `xi` to `xj`.
pub(crate) fn default_axes(xi: [f64; 3], xj: [f64; 3]) -> Result<[[f64; 3]; 3], StructError> {
    let Some(x) = unit(sub(xj, xi)) else {
        return invalid("zero length");
    };
    let (y, z);
    if isclose(xi[0], xj[0]) && isclose(xi[2], xj[2]) {
        // Vertical: y stays in the XY plane.
        y = if xj[1] > xi[1] { [-1.0, 0.0, 0.0] } else { [1.0, 0.0, 0.0] };
        z = [0.0, 0.0, 1.0];
    } else if isclose(xi[1], xj[1]) {
        y = [0.0, 1.0, 0.0];
        z = unit(cross(x, y)).unwrap_or([0.0, 0.0, 1.0]);
    } else {
        // Neither: z is horizontal, y has an upward component.
        let proj = [xj[0] - xi[0], 0.0, xj[2] - xi[2]];
        let zz = if xj[1] > xi[1] { cross(proj, x) } else { cross(x, proj) };
        let Some(zz) = unit(zz) else {
            return invalid("zero length");
        };
        z = zz;
        y = unit(cross(z, x)).unwrap_or([0.0, 1.0, 0.0]);
    }
    Ok([x, y, z])
}

/// Flexible length and local axes of a member whose end nodes are at `xi`, `xj` (before offsets).
pub(crate) fn member_geom(xi: [f64; 3], xj: [f64; 3], m: &Member) -> Result<MemberGeom, StructError> {
    let ei = [xi[0] + m.offset_i[0], xi[1] + m.offset_i[1], xi[2] + m.offset_i[2]];
    let ej = [xj[0] + m.offset_j[0], xj[1] + m.offset_j[1], xj[2] + m.offset_j[2]];
    let d = sub(ej, ei);
    let len = dot(d, d).sqrt();
    if !(len.is_finite() && len > 1e-12) {
        return invalid("flexible length is zero");
    }
    let mut t = match m.local_y {
        None => default_axes(ei, ej)?,
        Some(v) => {
            let x = scale(d, 1.0 / len);
            let vn = dot(v, v).sqrt();
            let ortho = sub(v, scale(x, dot(v, x)));
            let y = match unit(ortho) {
                Some(y) if vn > 0.0 && dot(ortho, ortho).sqrt() > 1e-9 * vn => y,
                _ => return invalid("local_y is zero or parallel to the member axis"),
            };
            [x, y, cross(x, y)]
        }
    };
    if m.rotation_deg != 0.0 {
        // Rodrigues about x; y and z are both perpendicular to x.
        let (s, c) = m.rotation_deg.to_radians().sin_cos();
        let [x, y, z] = t;
        let rot = |v: [f64; 3]| {
            let cv = cross(x, v);
            [v[0] * c + cv[0] * s, v[1] * c + cv[1] * s, v[2] * c + cv[2] * s]
        };
        t = [x, unit(rot(y)).unwrap_or(y), unit(rot(z)).unwrap_or(z)];
    }
    Ok(MemberGeom { len, t })
}

/// Solves `a x = b` in place (Gauss, partial pivoting); a zero pivot leaves that unknown at zero
/// (a fully released, decoupled mechanism such as torsion released at both ends).
pub(crate) fn solve(a: &mut [Vec<f64>], b: &mut [Vec<f64>]) {
    let n = a.len();
    for c in 0..n {
        let mut p = c;
        for r in c + 1..n {
            if a[r][c].abs() > a[p][c].abs() {
                p = r;
            }
        }
        a.swap(c, p);
        b.swap(c, p);
        let piv = a[c][c];
        if piv.abs() < 1e-300 {
            continue;
        }
        for r in c + 1..n {
            let f = a[r][c] / piv;
            if f != 0.0 {
                let (top, bot) = a.split_at_mut(r);
                for (x, y) in bot[0][c..].iter_mut().zip(&top[c][c..]) {
                    *x -= f * y;
                }
                let (bt, bb) = b.split_at_mut(r);
                for (x, y) in bb[0].iter_mut().zip(&bt[c]) {
                    *x -= f * y;
                }
            }
        }
    }
    for c in (0..n).rev() {
        let piv = a[c][c];
        for k in 0..b[c].len() {
            let mut s = b[c][k];
            for j in c + 1..n {
                s -= a[c][j] * b[j][k];
            }
            b[c][k] = if piv.abs() < 1e-300 { 0.0 } else { s / piv };
        }
    }
}

/// Condensed, expanded local stiffness (`Member3D.ke`).
pub(crate) fn local_k(e: f64, g: f64, s: &Section, len: f64, releases: &[bool; 12]) -> Mat12 {
    let (a, iy, iz, j, l) = (s.a, s.iy, s.iz, s.j, len);
    let (l2, l3) = (l * l, l * l * l);
    let mut k = [[0.0; 12]; 12];
    let mut set = |r: usize, c: usize, v: f64| {
        k[r][c] = v;
        k[c][r] = v;
    };
    set(0, 0, a * e / l);
    set(0, 6, -a * e / l);
    set(6, 6, a * e / l);
    set(1, 1, 12.0 * e * iz / l3);
    set(1, 7, -12.0 * e * iz / l3);
    set(7, 7, 12.0 * e * iz / l3);
    set(1, 5, 6.0 * e * iz / l2);
    set(1, 11, 6.0 * e * iz / l2);
    set(5, 7, -6.0 * e * iz / l2);
    set(7, 11, -6.0 * e * iz / l2);
    set(5, 5, 4.0 * e * iz / l);
    set(11, 11, 4.0 * e * iz / l);
    set(5, 11, 2.0 * e * iz / l);
    set(2, 2, 12.0 * e * iy / l3);
    set(2, 8, -12.0 * e * iy / l3);
    set(8, 8, 12.0 * e * iy / l3);
    set(2, 4, -6.0 * e * iy / l2);
    set(2, 10, -6.0 * e * iy / l2);
    set(4, 8, 6.0 * e * iy / l2);
    set(8, 10, 6.0 * e * iy / l2);
    set(4, 4, 4.0 * e * iy / l);
    set(10, 10, 4.0 * e * iy / l);
    set(4, 10, 2.0 * e * iy / l);
    set(3, 3, g * j / l);
    set(3, 9, -g * j / l);
    set(9, 9, g * j / l);
    condense(&k, releases)
}

/// Condensed, expanded local geometric stiffness for axial force `p` (tension positive), as
/// `Member3D.kg`: the uncondensed matrix times P/L, then its own static condensation of the released
/// DOFs. Linear in `p` (PyNite returns zeros for `P == 0`, the same thing).
pub(crate) fn local_kg(p: f64, s: &Section, len: f64, releases: &[bool; 12]) -> Mat12 {
    let (l, ip_a) = (len, (s.iy + s.iz) / s.a);
    let mut k = [[0.0; 12]; 12];
    let mut set = |r: usize, c: usize, v: f64| {
        k[r][c] = v * p / l;
        k[c][r] = v * p / l;
    };
    set(0, 0, 1.0);
    set(0, 6, -1.0);
    set(6, 6, 1.0);
    for (a, b, sg) in [(1, 7, 1.0), (2, 8, -1.0)] {
        // v (rot z) and w (rot -y): the same terms with the sign of the coupling flipped.
        let (ra, rb) = (if a == 1 { 5 } else { 4 }, if a == 1 { 11 } else { 10 });
        set(a, a, 6.0 / 5.0);
        set(b, b, 6.0 / 5.0);
        set(a, b, -6.0 / 5.0);
        set(a, ra, sg * l / 10.0);
        set(a, rb, sg * l / 10.0);
        set(b, ra, -sg * l / 10.0);
        set(b, rb, -sg * l / 10.0);
        set(ra, ra, 2.0 * l * l / 15.0);
        set(rb, rb, 2.0 * l * l / 15.0);
        set(ra, rb, -l * l / 30.0);
    }
    set(3, 3, ip_a);
    set(3, 9, -ip_a);
    set(9, 9, ip_a);
    condense(&k, releases)
}

/// `Member3D.consistent_m`: the consistent mass matrix of a piece of total mass `mass` (its sign is
/// dropped, as in PyNite). New: the torsional terms use the polar radius of gyration (Iy + Iz)/A;
/// PyNite uses J/A, far too small for an open section.
pub(crate) fn consistent_m(mass: f64, s: &Section, len: f64) -> Mat12 {
    let (l, r) = (len, (s.iy + s.iz) / s.a);
    let f = mass.abs() / 420.0;
    let mut m = [[0.0; 12]; 12];
    let mut set = |a: usize, b: usize, v: f64| {
        m[a][b] = v * f;
        m[b][a] = v * f;
    };
    for (a, b, v) in [
        (0, 0, 140.0),
        (0, 6, 70.0),
        (6, 6, 140.0),
        (1, 1, 156.0),
        (1, 5, 22.0 * l),
        (1, 7, 54.0),
        (1, 11, -13.0 * l),
        (2, 2, 156.0),
        (2, 4, -22.0 * l),
        (2, 8, 54.0),
        (2, 10, 13.0 * l),
        (3, 3, 140.0 * r),
        (3, 9, 70.0 * r),
        (9, 9, 140.0 * r),
        (4, 4, 4.0 * l * l),
        (4, 8, -13.0 * l),
        (4, 10, -3.0 * l * l),
        (5, 5, 4.0 * l * l),
        (5, 7, 13.0 * l),
        (5, 11, -3.0 * l * l),
        (7, 7, 156.0),
        (7, 11, -22.0 * l),
        (8, 8, 156.0),
        (8, 10, 22.0 * l),
        (10, 10, 4.0 * l * l),
        (11, 11, 4.0 * l * l),
    ] {
        set(a, b, v);
    }
    m
}

/// `Member3D.lumped_m`: a load mass `load_mass` at `x` along a piece of length `len`, split to the
/// ends' translations by the lever rule, with PyNite's rotary inertia (mass × distance²) on both
/// bending rotations of each end. New: the i end takes (L - x)/L of the mass; PyNite's `(1 - x)/L` is
/// right only for L = 1 and gives negative masses otherwise. `x` is kept on the piece (loads of
/// opposite sign can put their centroid off it), so no mass is ever negative.
pub(crate) fn lumped_m(load_mass: f64, x: f64, len: f64) -> Mat12 {
    let x = x.clamp(0.0, len);
    let (mi, mj) = (load_mass * (len - x) / len, load_mass * x / len);
    let mut m = [[0.0; 12]; 12];
    for k in 0..3 {
        m[k][k] = mi;
        m[6 + k][6 + k] = mj;
    }
    for k in [4, 5] {
        m[k][k] = mi * x * x;
        m[6 + k][6 + k] = mj * (len - x) * (len - x);
    }
    m
}

/// `Member3D.m`: the lumped and consistent mass, condensed for the released DOFs as the stiffness is.
pub(crate) fn local_m(lumped: &Mat12, consistent: &Mat12, releases: &[bool; 12]) -> Mat12 {
    let mut m = *lumped;
    for (row, c) in m.iter_mut().zip(consistent) {
        for (a, b) in row.iter_mut().zip(c) {
            *a += b;
        }
    }
    condense(&m, releases)
}

/// `Member3D._partition` + condensation: `k11 - k12 k22⁻¹ k21` over the free DOFs, the released
/// rows and columns left zero.
fn condense(k: &Mat12, releases: &[bool; 12]) -> Mat12 {
    let free: Vec<usize> = (0..12).filter(|i| !releases[*i]).collect();
    let rel: Vec<usize> = (0..12).filter(|i| releases[*i]).collect();
    if rel.is_empty() {
        return *k;
    }
    let pick = |rows: &[usize], cols: &[usize]| -> Vec<Vec<f64>> { rows.iter().map(|r| cols.iter().map(|c| k[*r][*c]).collect()).collect() };
    let k11 = pick(&free, &free);
    let k12 = pick(&free, &rel);
    let mut k22 = pick(&rel, &rel);
    let mut x = pick(&rel, &free); // k22⁻¹ k21
    solve(&mut k22, &mut x);
    let mut out = [[0.0; 12]; 12];
    for (ri, r) in free.iter().enumerate() {
        for (ci, c) in free.iter().enumerate() {
            let corr: f64 = (0..rel.len()).map(|q| k12[ri][q] * x[q][ci]).sum();
            out[*r][*c] = k11[ri][ci] - corr;
        }
    }
    out
}

/// `Tᵀ k T` with the same 3×3 direction-cosine block on every 3-DOF group (`N` = 12 or 24).
pub(crate) fn transform<const N: usize>(t: &[[f64; 3]; 3], k: &[[f64; N]; N]) -> [[f64; N]; N] {
    let mut tk = [[0.0; N]; N]; // k T
    for r in 0..N {
        for c in 0..N {
            let (cb, cc) = (c / 3 * 3, c % 3);
            tk[r][c] = (0..3).map(|q| k[r][cb + q] * t[q][cc]).sum();
        }
    }
    let mut out = [[0.0; N]; N];
    for r in 0..N {
        let (rb, rc) = (r / 3 * 3, r % 3);
        for c in 0..N {
            out[r][c] = (0..3).map(|q| t[q][rc] * tk[rb + q][c]).sum();
        }
    }
    out
}

/// Global stiffness at the nodes: `A (Tᵀ k T) Aᵀ`, `A = [I 0; skew(o) I]` per end (spec G3).
pub(crate) fn global_k(geom: &MemberGeom, k_local: &Mat12, m: &Member) -> Mat12 {
    to_nodes(geom, k_local, m.offset_i, m.offset_j)
}

/// `global_k` for any local 12×12 (stiffness or mass) and the piece's end offsets.
pub(crate) fn to_nodes(geom: &MemberGeom, k_local: &Mat12, offset_i: [f64; 3], offset_j: [f64; 3]) -> Mat12 {
    let kg = transform(&geom.t, k_local);
    if offset_i == [0.0; 3] && offset_j == [0.0; 3] {
        return kg;
    }
    let mut a = [[0.0; 12]; 12];
    for (end, o) in [offset_i, offset_j].iter().enumerate() {
        let b = end * 6;
        for q in 0..6 {
            a[b + q][b + q] = 1.0;
        }
        // moment_node = moment_end + o × force_end
        let skew = [[0.0, -o[2], o[1]], [o[2], 0.0, -o[0]], [-o[1], o[0], 0.0]];
        for r in 0..3 {
            for c in 0..3 {
                a[b + 3 + r][b + c] = skew[r][c];
            }
        }
    }
    let mut ak = [[0.0; 12]; 12];
    for r in 0..12 {
        for c in 0..12 {
            ak[r][c] = (0..12).map(|q| a[r][q] * kg[q][c]).sum();
        }
    }
    let mut out = [[0.0; 12]; 12];
    for r in 0..12 {
        for c in 0..12 {
            out[r][c] = (0..12).map(|q| ak[r][q] * a[c][q]).sum();
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const E: f64 = 210000.0;
    const G: f64 = 80769.0;
    const L: f64 = 1000.0;
    fn sec() -> Section {
        Section { a: 119.63, iy: 3000.0, iz: 8508.8, j: 100.0, zy: None, zz: None }
    }
    fn member() -> Member {
        Member {
            i: "a".into(),
            j: "b".into(),
            material: "m".into(),
            section: "s".into(),
            rotation_deg: 0.0,
            local_y: None,
            releases: [false; 12],
            kind: Default::default(),
            offset_i: [0.0; 3],
            offset_j: [0.0; 3],
        }
    }
    fn near(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * b.abs().max(1e-300), "{a} vs {b}");
    }

    #[test]
    fn axial_and_bending_terms() {
        let s = sec();
        let k = local_k(E, G, &s, L, &[false; 12]);
        near(k[0][0], E * s.a / L);
        near(k[1][1], 12.0 * E * s.iz / L.powi(3));
        near(k[1][5], 6.0 * E * s.iz / L.powi(2));
        near(k[5][5], 4.0 * E * s.iz / L);
        near(k[5][11], 2.0 * E * s.iz / L);
    }

    /// `Member3D.kg(1000)` from PyNite 3.2.1 for this section, L = 1000, Ry released at i and Rz at j.
    #[test]
    fn geometric_stiffness_matches_pynite() {
        let mut r = [false; 12];
        r[4] = true;
        r[11] = true;
        let ip = 96.20329348825545;
        #[rustfmt::skip]
        let want: Mat12 = [
            [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 1.125, 0.0, 0.0, 0.0, 125.0, 0.0, -1.125, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.125, 0.0, 0.0, 0.0, 0.0, 0.0, -1.125, 0.0, -125.0, 0.0],
            [0.0, 0.0, 0.0, ip, 0.0, 0.0, 0.0, 0.0, 0.0, -ip, 0.0, 0.0],
            [0.0; 12],
            [0.0, 125.0, 0.0, 0.0, 0.0, 125000.00000000001, 0.0, -125.0, 0.0, 0.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, -1.125, 0.0, 0.0, 0.0, -125.0, 0.0, 1.125, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, -1.125, 0.0, 0.0, 0.0, 0.0, 0.0, 1.125, 0.0, 125.0, 0.0],
            [0.0, 0.0, 0.0, -ip, 0.0, 0.0, 0.0, 0.0, 0.0, ip, 0.0, 0.0],
            [0.0, 0.0, -125.0, 0.0, 0.0, 0.0, 0.0, 0.0, 125.0, 0.0, 125000.00000000001, 0.0],
            [0.0; 12],
        ];
        let k = local_kg(1000.0, &sec(), L, &r);
        for (row, wrow) in k.iter().zip(&want) {
            for (a, b) in row.iter().zip(wrow) {
                assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} vs {b}");
            }
        }
        assert_eq!(local_kg(0.0, &sec(), L, &r), [[0.0; 12]; 12]);
    }

    /// A 10 kg-equivalent load mass 300 along a 1000 piece: 7 to the i end, 3 to the j end, rotary
    /// inertia 7 × 300² and 3 × 700² on both bending rotations; never negative, even off the piece.
    #[test]
    fn lumped_mass_splits_by_the_lever_rule() {
        let m = lumped_m(10.0, 300.0, 1000.0);
        for k in 0..3 {
            near(m[k][k], 7.0);
            near(m[6 + k][6 + k], 3.0);
        }
        for k in [4, 5] {
            near(m[k][k], 7.0 * 300.0 * 300.0);
            near(m[6 + k][6 + k], 3.0 * 700.0 * 700.0);
        }
        assert!(lumped_m(10.0, 1500.0, 1000.0).iter().flatten().all(|v| *v >= 0.0));
    }

    #[test]
    fn release_rz_at_j_condenses() {
        let s = sec();
        let mut r = [false; 12];
        r[11] = true;
        let k = local_k(E, G, &s, L, &r);
        assert!(k[11].iter().all(|v| *v == 0.0) && k.iter().all(|row| row[11] == 0.0));
        near(k[1][1], 3.0 * E * s.iz / L.powi(3));
    }

    #[test]
    fn pynite_default_axes() {
        let m = member();
        let rows = |xi, xj| member_geom(xi, xj, &m).unwrap().t;
        // Member3D.T "horizontal" branch (Yi == Yj): y = [0,1,0], z = x × y.
        assert_eq!(rows([0.0; 3], [1000.0, 0.0, 0.0]), [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        // "Vertical" branch, Yj > Yi: y = [-1,0,0], z = [0,0,1].
        assert_eq!(rows([0.0; 3], [0.0, 1000.0, 0.0]), [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        // "Vertical" branch, Yj < Yi: y = [1,0,0], z = [0,0,1].
        assert_eq!(rows([0.0; 3], [0.0, -1000.0, 0.0]), [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        // Neither branch, Yj > Yi: z = proj × x = [0,0,1], y = z × x = [-s, s, 0], s = 1/sqrt(2).
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let t = rows([0.0; 3], [1000.0, 1000.0, 0.0]);
        for (got, want) in t.iter().flatten().zip([s, s, 0.0, -s, s, 0.0, 0.0, 0.0, 1.0]) {
            assert!((got - want).abs() < 1e-12);
        }
    }

    #[test]
    fn local_y_parallel_or_zero_is_invalid() {
        use crate::model::*;
        for v in [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]] {
            let mut m = member();
            m.local_y = Some(v);
            assert!(matches!(member_geom([0.0; 3], [1000.0, 0.0, 0.0], &m), Err(StructError::Invalid { .. })));

            let mut model = Model::default();
            model.nodes.insert("a".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
            model.nodes.insert("b".into(), Node { x: 1000.0, y: 0.0, z: 0.0 });
            model.materials.insert("m".into(), Material { e: E, g: G, nu: 0.3, weight_density: 0.0, fy: None });
            model.sections.insert("s".into(), sec());
            model.members.insert("beam7".into(), m);
            match model.validate() {
                Err(StructError::Invalid { what }) => assert!(what.contains("beam7"), "{what}"),
                other => panic!("{other:?}"),
            }
        }
        let mut m = member();
        m.local_y = Some([0.0, 0.0, 1.0]);
        let t = member_geom([0.0; 3], [1000.0, 0.0, 0.0], &m).unwrap().t;
        assert_eq!(t[1], [0.0, 0.0, 1.0]);
        assert_eq!(t[2], [0.0, -1.0, 0.0]);
    }

    /// Largest |K r| over the six rigid-body modes, relative to |K|max · |r|max.
    fn rigid_residual(k: &Mat12, xi: [f64; 3], xj: [f64; 3]) -> f64 {
        let mut worst = 0.0f64;
        let kmax = k.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        for mode in 0..6 {
            let mut r = [0.0; 12];
            for (n, x) in [xi, xj].iter().enumerate() {
                let mut u = [0.0; 3];
                let mut th = [0.0; 3];
                if mode < 3 {
                    u[mode] = 1.0;
                } else {
                    th[mode - 3] = 1.0;
                    u = cross(th, *x);
                }
                r[n * 6..n * 6 + 3].copy_from_slice(&u);
                r[n * 6 + 3..n * 6 + 6].copy_from_slice(&th);
            }
            let rmax = r.iter().fold(0.0f64, |a, v| a.max(v.abs()));
            for row in k {
                let f: f64 = row.iter().zip(&r).map(|(a, b)| a * b).sum();
                worst = worst.max(f.abs() / (kmax * rmax));
            }
        }
        worst
    }

    #[test]
    fn offset_moves_force_to_node() {
        let mut m = member();
        m.offset_i = [0.0, 0.0, 100.0];
        m.offset_j = [0.0, 0.0, 100.0]; // keeps the axis along x and L = 1000
        let (xi, xj) = ([0.0; 3], [1000.0, 0.0, 0.0]);
        let g = member_geom(xi, xj, &m).unwrap();
        let k = global_k(&g, &local_k(E, G, &sec(), g.len, &[false; 12]), &m);
        assert!(rigid_residual(&k, xi, xj) < 1e-9);
        // Unit x translation of node i: end force EA/L along x, node moment = o × F with
        // o = (0,0,100), F = (EA/L,0,0) -> (0, 100 EA/L, 0): about Y.
        let ea_l = E * sec().a / g.len;
        near(k[0][0], ea_l);
        near(k[4][0], 100.0 * ea_l);
    }

    #[test]
    fn global_k_is_symmetric_and_rigid_modes_free() {
        let mut m = member();
        m.offset_i = [10.0, -20.0, 30.0];
        m.offset_j = [-5.0, 15.0, 25.0];
        m.rotation_deg = 25.0;
        m.releases[5] = true;
        m.releases[10] = true;
        let (xi, xj) = ([100.0, 200.0, -50.0], [1200.0, 900.0, 700.0]);
        let g = member_geom(xi, xj, &m).unwrap();
        let k = global_k(&g, &local_k(E, G, &sec(), g.len, &m.releases), &m);
        let kmax = k.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        for r in 0..12 {
            for c in 0..12 {
                assert!((k[r][c] - k[c][r]).abs() <= 1e-12 * kmax);
            }
        }
        assert!(rigid_residual(&k, xi, xj) < 1e-9);
    }
}
