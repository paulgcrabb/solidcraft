//! Rectangular plate element, adapted from PyNite `Plate3D.py` (MIT, see the notice in `lib.rs`):
//! 12-term polynomial bending (`ke_b`, `_C`, `_Q`, `_a`), isoparametric plane-stress membrane
//! (`ke_m`, `B_m`, `Dm`) with PyNite's weak drilling spring, the transformation (`T`), surface
//! pressure (`fer`) and the internal moments, shears and membrane stresses at a point (`moment`,
//! `shear`, `membrane`).
//!
//! Differences from PyNite: `ke_b` is PyNite's closed-form 12 × 12 matrix evaluated as
//! `∫ Bᵀ D B dA` by an exact 3 × 3 Gauss rule (the integrand is a polynomial of degree 4 in each
//! direction), and `[C]⁻¹` is built on the plate's unit square and scaled back, which keeps it well
//! conditioned for long plates. Two deliberate departures, both so that the reported numbers are
//! right: PyNite's moment recovery scales by `kx_mod`/`ky_mod` although its bending stiffness does
//! not, so stiffness modifiers other than 1 are refused ("not supported yet"); and PyNite's
//! recovery uses `G t³/(12 (1 - ν²))` for the twisting term, which over-reports Mxy (and the Mxy
//! terms of the shears) by `1/(1 - ν²)`, while its stiffness uses `G t³/12 = D (1 - ν)/2`. This port
//! recovers with the stiffness's constitutive matrix (plate theory). New code: the rectangle check.

#![allow(clippy::needless_range_loop)] // fixed small matrices: index loops read best

use std::marker::PhantomData;

use crate::error::StructError;
use crate::member::{Element, cross, transform};
use crate::model::{Combo, Model, Plate};
use crate::quad::{M, add_btdb, dot, extrapolate, gauss, mat_vec, mul, sub, unit};
use crate::results::Results;

/// Exponents (of x, y) of the 12 terms of the bending displacement function (`_C`).
const TERMS: [(i32, i32); 12] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3), (3, 1), (1, 3)];

/// Local 24-DOF position of unexpanded bending DOF `k` (w, rx, ry per node): no sign changes.
fn bend_dof(k: usize) -> usize {
    6 * (k / 3) + 2 + k % 3
}

/// Local 24-DOF position of unexpanded membrane DOF `k` (u, v per node).
fn mem_dof(k: usize) -> usize {
    6 * (k / 2) + k % 2
}

/// `a⁻¹`, or `None` for a singular (or non-finite) matrix. Gauss-Jordan with partial pivoting.
fn invert<const N: usize>(a: &M<N, N>) -> Option<M<N, N>> {
    let mut m = *a;
    let mut inv = [[0.0; N]; N];
    for k in 0..N {
        inv[k][k] = 1.0;
    }
    for c in 0..N {
        let mut p = c;
        for r in c + 1..N {
            if m[r][c].abs() > m[p][c].abs() {
                p = r;
            }
        }
        let pivot = m[p][c];
        if !pivot.is_finite() || pivot.abs() < 1e-12 {
            return None;
        }
        m.swap(c, p);
        inv.swap(c, p);
        for k in 0..N {
            m[c][k] /= pivot;
            inv[c][k] /= pivot;
        }
        for r in 0..N {
            if r != c {
                let f = m[r][c];
                for k in 0..N {
                    m[r][k] -= f * m[c][k];
                    inv[r][k] -= f * inv[c][k];
                }
            }
        }
    }
    inv.iter().flatten().all(|v| v.is_finite()).then_some(inv)
}

/// The geometry of a plate and its material, everything its matrices and results need.
pub(crate) struct Slab {
    /// Width (i to j) and height (i to n).
    w: f64,
    h: f64,
    /// Rows = local x, y, z in global axes (`T`).
    dc: [[f64; 3]; 3],
    e: f64,
    nu: f64,
    t: f64,
    /// `[C]⁻¹` (`_a` = `ci · d`): bending constants from the 12 bending displacements.
    ci: M<12, 12>,
}

impl Slab {
    /// `Err` (a plain reason) for four nodes that aren't a rectangle (sides perpendicular to 1e-9
    /// relative, which also makes them coplanar) or have a side of zero length.
    pub(crate) fn new(p: &[[f64; 3]; 4], t: f64, e: f64, nu: f64) -> Result<Self, String> {
        let side = |k: usize| sub(p[(k + 1) % 4], p[k]);
        let len = |v: [f64; 3]| dot(v, v).sqrt();
        for k in 0..4 {
            let l = len(side(k));
            if !(l.is_finite() && l > 1e-12) {
                return Err("has a side of zero length".into());
            }
        }
        for k in 0..4 {
            let (a, b) = (side(k), side((k + 1) % 4));
            if dot(a, b).abs() > 1e-9 * len(a) * len(b) {
                return Err("is not a rectangle: its sides are not perpendicular (use a quad for other shapes)".into());
            }
        }
        let (w, h) = (len(side(0)), len(sub(p[3], p[0])));
        let ex = unit(side(0)).ok_or("has a side of zero length")?;
        let z = unit(cross(ex, sub(p[3], p[0]))).ok_or("has a side of zero length")?;
        let dc = [ex, cross(z, ex), z];

        // [C] on the unit square: a' = a·Wᵖ·Hᵠ per term, rotations scaled by H and W (rows).
        let corners: [(f64, f64); 4] = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let mut c = [[0.0; 12]; 12];
        for (n, &(x, y)) in corners.iter().enumerate() {
            for (k, &(px, py)) in TERMS.iter().enumerate() {
                let term = |dx: i32, dy: i32| if dx < 0 || dy < 0 { 0.0 } else { x.powi(dx) * y.powi(dy) };
                c[3 * n][k] = term(px, py);
                c[3 * n + 1][k] = f64::from(py) * term(px, py - 1);
                c[3 * n + 2][k] = -f64::from(px) * term(px - 1, py);
            }
        }
        let cinv = invert(&c).ok_or("has a singular displacement matrix")?;
        let mut ci = [[0.0; 12]; 12];
        for (k, &(px, py)) in TERMS.iter().enumerate() {
            let scale = 1.0 / (w.powi(px) * h.powi(py));
            for r in 0..12 {
                let rot = [1.0, h, w][r % 3];
                ci[k][r] = scale * cinv[k][r] * rot;
            }
        }
        Ok(Slab { w, h, dc, e, nu, t, ci })
    }

    /// Bending curvature coefficients `[Q]` (`_Q`) at (x, y).
    fn q(x: f64, y: f64) -> M<3, 12> {
        [
            [0.0, 0.0, 0.0, -2.0, 0.0, 0.0, -6.0 * x, -2.0 * y, 0.0, 0.0, -6.0 * x * y, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, -2.0, 0.0, 0.0, -2.0 * x, -6.0 * y, 0.0, -6.0 * x * y],
            [0.0, 0.0, 0.0, 0.0, -2.0, 0.0, 0.0, -4.0 * x, -4.0 * y, 0.0, -6.0 * x * x, -6.0 * y * y],
        ]
    }

    fn g(&self) -> f64 {
        self.e / (2.0 * (1.0 + self.nu))
    }

    /// The bending constitutive matrix, for the stiffness and for the results alike: the twisting
    /// term is `G t³/12 = D (1 - ν)/2` (PyNite's recovery lacks the `1 - ν²`, see the module note).
    fn db(&self) -> M<3, 3> {
        let (e, nu) = (self.e, self.nu);
        let f = self.t.powi(3) / (12.0 * (1.0 - nu * nu));
        [[f * e, f * nu * e, 0.0], [f * nu * e, f * e, 0.0], [0.0, 0.0, f * self.g() * (1.0 - nu * nu)]]
    }

    fn dm(&self) -> M<3, 3> {
        let (e, nu) = (self.e, self.nu);
        let f = 1.0 / (1.0 - nu * nu);
        [[f * e, f * nu * e, 0.0], [f * nu * e, f * e, 0.0], [0.0, 0.0, self.g()]]
    }

    /// Membrane strain-displacement matrix at natural coordinates (r, s) (`B_m`).
    fn b_m(&self, r: f64, s: f64) -> M<3, 8> {
        let dn = [[s - 1.0, -s + 1.0, s + 1.0, -s - 1.0], [r - 1.0, -r - 1.0, r + 1.0, -r + 1.0]];
        let mut b = [[0.0; 8]; 3];
        for a in 0..4 {
            let (dx, dy) = (dn[0][a] / 4.0 * 2.0 / self.w, dn[1][a] / 4.0 * 2.0 / self.h);
            b[0][2 * a] = dx;
            b[1][2 * a + 1] = dy;
            b[2][2 * a] = dy;
            b[2][2 * a + 1] = dx;
        }
        b
    }

    /// Local stiffness `ke_b + ke_m`, with the drilling spring at 1/1000 of the smallest bending
    /// rotation diagonal (PyNite 'ke_b' end).
    fn ke(&self) -> M<24, 24> {
        // ke_b: exact 3-point Gauss rule over [0, w] × [0, h].
        let g3 = (0.6f64).sqrt();
        let rule = [(-g3, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g3, 5.0 / 9.0)];
        let d = self.db();
        let mut kb = [[0.0; 12]; 12];
        for &(a, wa) in &rule {
            for &(b, wb) in &rule {
                let (x, y) = (self.w / 2.0 * (a + 1.0), self.h / 2.0 * (b + 1.0));
                let bm = mul(&Self::q(x, y), &self.ci);
                add_btdb(&mut kb, &bm, &d, wa * wb * self.w / 2.0 * self.h / 2.0);
            }
        }
        let rz = (0..12).filter(|k| k % 3 != 0).map(|k| kb[k][k].abs()).fold(f64::INFINITY, f64::min) / 1000.0;
        let mut k = [[0.0; 24]; 24];
        for r in 0..12 {
            for c in 0..12 {
                k[bend_dof(r)][bend_dof(c)] = kb[r][c];
            }
        }
        for n in 0..4 {
            k[6 * n + 5][6 * n + 5] = rz;
        }
        // ke_m: 2 × 2 Gauss points, constant Jacobian determinant w·h/4.
        let dm = self.dm();
        let mut km = [[0.0; 8]; 8];
        for (r, s) in gauss() {
            add_btdb(&mut km, &self.b_m(r, s), &dm, self.w * self.h / 4.0);
        }
        for r in 0..8 {
            for c in 0..8 {
                k[mem_dof(r)][mem_dof(c)] += self.t * km[r][c];
            }
        }
        k
    }

    /// Global stiffness `Tᵀ ke T`.
    pub(crate) fn k_global(&self) -> M<24, 24> {
        transform(&self.dc, &self.ke())
    }

    /// Global node forces of the fixed-end reactions for a surface pressure of 1 (`fer`, then
    /// `FER = Tᵀ fer`): PyNite's `-4·p·c·b·[1/4, c/12, -b/12, ...]` per node (w, rx, ry).
    fn unit_fer(&self) -> [f64; 24] {
        let (b, c) = (self.w / 2.0, self.h / 2.0);
        let area = 4.0 * b * c;
        let (sx, sy) = ([1.0, 1.0, -1.0, -1.0], [-1.0, 1.0, 1.0, -1.0]);
        let mut out = [0.0; 24];
        for n in 0..4 {
            let local_f = [0.0, 0.0, -area / 4.0];
            let local_m = [-area * sx[n] * c / 12.0, -area * sy[n] * b / 12.0, 0.0];
            for k in 0..3 {
                out[6 * n + k] = (0..3).map(|q| self.dc[q][k] * local_f[q]).sum();
                out[6 * n + 3 + k] = (0..3).map(|q| self.dc[q][k] * local_m[q]).sum();
            }
        }
        out
    }

    /// Global node displacements (i, j, m, n) to local (`d = T D`).
    fn local(&self, d: &[f64; 24]) -> [f64; 24] {
        std::array::from_fn(|r| {
            let b = r / 3 * 3;
            (0..3).map(|c| self.dc[r % 3][c] * d[b + c]).sum()
        })
    }
}

/// A plate in the assembly.
pub(crate) struct PlateEl {
    pub nodes: [usize; 4],
    k: Vec<f64>,
    unit_fer: [f64; 24],
    /// (case, pressure) of this plate.
    pressures: Vec<(String, f64)>,
}

impl PlateEl {
    pub(crate) fn new(nodes: [usize; 4], slab: &Slab, pressures: Vec<(String, f64)>) -> Self {
        PlateEl { nodes, k: slab.k_global().iter().flatten().copied().collect(), unit_fer: slab.unit_fer(), pressures }
    }
}

impl Element for PlateEl {
    fn nodes(&self) -> &[usize] {
        &self.nodes
    }
    fn k_global(&self) -> Vec<f64> {
        self.k.clone()
    }
    fn fer_global(&self, _model: &Model, combo: &Combo) -> Result<Vec<f64>, StructError> {
        let mut p = 0.0;
        for (case, factor) in &combo.factors {
            for (c, pressure) in &self.pressures {
                if c == case {
                    p += factor * pressure;
                }
            }
        }
        Ok(self.unit_fer.iter().map(|x| p * x).collect())
    }
}

/// Internal forces at a point of one plate for one combination, as PyNite's `Plate3D` reports them,
/// always in the plate's local axes (PyNite ignores its `local` argument). `x`, `y` are plate-local
/// coordinates in length units from the i node (x towards j, y towards n), each clamped to the
/// plate; NaN gives NaN. Moments and shears are per unit length, membrane stresses per unit area.
pub struct PlateView<'a> {
    slab: Slab,
    /// Local node displacements.
    d: [f64; 24],
    _results: PhantomData<&'a Results>,
}

impl PlateView<'_> {
    /// The bending constants `a = [C]⁻¹ d` (`_a`).
    fn a(&self) -> [f64; 12] {
        let d: [f64; 12] = std::array::from_fn(|k| self.d[bend_dof(k)]);
        mat_vec(&self.slab.ci, &d)
    }

    fn clamp(&self, x: f64, y: f64) -> (f64, f64) {
        (x.clamp(0.0, self.slab.w), y.clamp(0.0, self.slab.h))
    }

    /// [Mx, My, Mxy] (`moment`, with PyNite's sign: `-Db Q a`).
    pub fn moment(&self, x: f64, y: f64) -> [f64; 3] {
        let (x, y) = self.clamp(x, y);
        let m = mat_vec(&self.slab.db(), &mat_vec(&Slab::q(x, y), &self.a()));
        m.map(|v| -v)
    }

    /// [Qx, Qy] (`shear`).
    pub fn shear(&self, x: f64, y: f64) -> [f64; 2] {
        let (x, y) = self.clamp(x, y);
        let (db, a) = (self.slab.db(), self.a());
        let o = 0.0;
        // Derivatives of the curvature rows with respect to x, then y.
        let dx = [
            [o, o, o, o, o, o, -6.0, o, o, o, -6.0 * y, o],
            [o, o, o, o, o, o, o, o, -2.0, o, o, -6.0 * y],
            [o, o, o, o, o, o, o, -4.0, o, o, -12.0 * x, o],
        ];
        let dy = [
            [o, o, o, o, o, o, o, -2.0, o, o, -6.0 * x, o],
            [o, o, o, o, o, o, o, o, o, -6.0, o, -6.0 * x],
            [o, o, o, o, o, o, o, o, -4.0, o, o, -12.0 * y],
        ];
        let (mx, my) = (mat_vec(&db, &mat_vec(&dx, &a)), mat_vec(&db, &mat_vec(&dy, &a)));
        [mx[0] + my[2], my[1] + mx[2]]
    }

    /// [Sx, Sy, Txy] (`membrane`): stresses at the Gauss points, extrapolated.
    pub fn membrane(&self, x: f64, y: f64) -> [f64; 3] {
        let (x, y) = self.clamp(x, y);
        let (r, s) = (-1.0 + 2.0 * x / self.slab.w, -1.0 + 2.0 * y / self.slab.h);
        let (dm, h) = (self.slab.dm(), extrapolate(r, s));
        let d: [f64; 8] = std::array::from_fn(|k| self.d[mem_dof(k)]);
        let mut sg = [0.0; 3];
        for ((gr, gs), w) in gauss().into_iter().zip(h) {
            let at = mat_vec(&dm, &mat_vec(&self.slab.b_m(gr, gs), &d));
            for k in 0..3 {
                sg[k] += w * at[k];
            }
        }
        sg
    }
}

/// The slab of plate `name` in `model` (`Err` names it).
pub(crate) fn slab_of(model: &Model, name: &str, q: &Plate) -> Result<Slab, StructError> {
    let invalid = |what: String| StructError::Invalid { what: format!("plate {name} {what}") };
    let mut p = [[0.0; 3]; 4];
    for (slot, n) in p.iter_mut().zip([&q.i, &q.j, &q.m, &q.n]) {
        let node = model.nodes.get(n).ok_or_else(|| invalid(format!("names node {n}, which does not exist")))?;
        *slot = [node.x, node.y, node.z];
    }
    let mat = model.materials.get(&q.material).ok_or_else(|| invalid(format!("names material {}, which does not exist", q.material)))?;
    Slab::new(&p, q.t, mat.e, mat.nu).map_err(invalid)
}

impl Results {
    /// Internal forces of `plate` for `combo`, from the node displacements. `model` must be the one
    /// that was analysed.
    pub fn plate<'a>(&'a self, model: &'a Model, combo: &str, plate: &str) -> Result<PlateView<'a>, StructError> {
        let invalid = |what: String| Err(StructError::Invalid { what });
        let c = match self.combos.get(combo) {
            Some(crate::results::ComboOutcome::Solved(c)) => c,
            Some(crate::results::ComboOutcome::Failed(e)) => return invalid(format!("combination {combo} failed: {e}")),
            None => return invalid(format!("combination {combo} was not solved")),
        };
        let Some(q) = model.plates.get(plate) else { return invalid(format!("plate {plate} does not exist")) };
        let slab = slab_of(model, plate, q)?;
        let mut dg = [0.0; 24];
        for (k, n) in [&q.i, &q.j, &q.m, &q.n].into_iter().enumerate() {
            let Some(u) = c.displacements.get(n) else { return invalid(format!("no displacement for node {n}")) };
            dg[6 * k..6 * k + 6].copy_from_slice(u);
        }
        Ok(PlateView { d: slab.local(&dg), slab, _results: PhantomData })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// PyNite 3.2.1 `Plate3D.Ke()` for this plate (a 1000 × 800 rectangle in an inclined plane,
    /// E 200000, ν 0.3, t 10), printed with `repr`.
    #[rustfmt::skip]
    const PYNITE_K: [[f64; 24]; 24] = [
        [686318.3760683765, 648846.4590964596, 74423.22954822953, -20268.620268620278, 2991.4529914529894, -46520.14652014654, -161192.4603174603, -47598.74847374839, -227096.07753357763, -1912.9019129019152, 9879.934879934879, -23585.67358567359, -422485.19536019553, -423668.65079365106, 2451.388888888988, -9035.409035409042, -702.0757020757037, -16666.666666666675, -102640.72039072064, -177579.05982906013, 150221.45909645924, -25559.625559625565, -11253.561253561256, -28612.128612128618],
        [648846.4590964594, 757746.947496948, -217280.3724053727, 20268.620268620278, -2991.4529914529894, 46520.14652014654, -29283.73015873007, 64998.01587301603, -188654.83821733837, 1912.9019129019152, -9879.934879934879, 23585.67358567359, -423668.650793651, -458199.4810744813, 68977.18253968268, 9035.409035409042, 702.0757020757037, 16666.666666666675, -195894.0781440784, -364545.48229548277, 336958.0280830285, 25559.625559625565, 11253.561253561256, 28612.128612128618],
        [74423.22954822946, -217280.37240537268, 583667.5061050064, 10134.310134310137, -1495.7264957264952, 23260.073260073263, -263726.11416361417, -225284.87484737494, -76928.15170940149, 956.4509564509574, -4939.9674399674395, 11792.836792836793, 2451.388888889034, 68977.1825396827, -133093.82631257636, 4517.704517704519, 351.0378510378513, 8333.333333333336, 186851.49572649578, 373588.064713065, -373645.52808302856, 12779.81277981278, 5626.780626780627, 14306.064306064307],
        [-20268.62026862027, 20268.62026862027, 10134.310134310135, 14996336.996337, 9619047.619047621, 10706959.70695971, -16361.416361416359, 16361.416361416359, 8180.7081807081795, 6534391.5343915345, 4717134.717134717, 3634513.634513635, 9035.409035409037, -9035.409035409037, -4517.704517704518, 4356939.356939358, 3170533.170533171, 2372812.3728123736, 27594.62759462759, -27594.62759462759, -13797.313797313795, 7089947.089947091, 4460724.460724461, 5258445.25844526],
        [2991.4529914529926, -2991.4529914529926, -1495.7264957264963, 9619047.61904762, 11846153.846153848, -4406593.406593407, -19017.094017094016, 19017.094017094016, 9508.547008547008, 4717134.717134717, 5258445.258445258, -1082621.0826210824, 702.0757020757017, -702.0757020757017, -351.0378510378508, 3170533.1705331705, 3569393.5693935696, -797720.7977207982, 15323.565323565319, -15323.565323565319, -7661.7826617826595, 4460724.460724461, 4061864.0618640613, 797720.7977207986],
        [-46520.14652014652, 46520.14652014652, 23260.07326007326, 10706959.706959706, -4406593.406593407, 30250915.75091575, 5311.35531135531, -5311.35531135531, -2655.677655677655, 3634513.6345136343, -1082621.0826210824, 9434269.434269434, 16666.666666666664, -16666.666666666664, -8333.333333333332, 2372812.3728123726, -797720.7977207982, 6341066.341066341, 24542.124542124533, -24542.124542124533, -12271.062271062267, 5258445.258445259, 797720.7977207986, 8921448.921448922],
        [-161192.46031746027, -29283.73015873008, -263726.1141636142, -16361.416361416364, -19017.09401709402, 5311.35531135531, 368858.05860805884, 252021.06227106246, 233153.38827838842, -37769.63776963778, -32010.58201058202, -11518.111518111527, -102640.72039072064, -195894.07814407843, 186851.4957264958, -27594.6275946276, -15323.565323565326, -24542.124542124548, -105024.87789987789, -26843.25396825395, -156278.76984126988, -14122.91412291413, -10877.085877085881, -6491.656491656497],
        [-47598.748473748354, 64998.01587301604, -225284.87484737494, 16361.416361416364, 19017.09401709402, -5311.35531135531, 252021.0622710624, 440286.6300366303, -376010.5311355315, 37769.63776963778, 32010.58201058202, 11518.111518111527, -177579.05982906013, -364545.48229548277, 373588.06471306505, 27594.6275946276, 15323.565323565326, 24542.124542124548, -26843.25396825395, -140739.16361416373, 227707.34126984153, 14122.91412291413, 10877.085877085881, 6491.656491656497],
        [-227096.0775335776, -188654.83821733834, -76928.15170940153, 8180.708180708181, 9508.547008547008, -2655.6776556776545, 233153.38827838836, -376010.53113553143, 1218588.1410256417, 18884.818884818887, 16005.291005291008, 5759.055759055761, 150221.4590964592, 336958.0280830285, -373645.5280830286, 13797.313797313798, 7661.782661782662, 12271.062271062272, -156278.7698412698, 227707.3412698415, -768014.4612332116, 7061.457061457063, 5438.54293854294, 3245.828245828247],
        [-1912.9019129019139, 1912.9019129019139, 956.4509564509569, 6534391.5343915345, 4717134.717134717, 3634513.634513635, -37769.637769637775, 37769.637769637775, 18884.818884818887, 19880341.880341884, 15724053.724053724, 8264957.264957265, 25559.625559625558, -25559.625559625558, -12779.812779812779, 7089947.089947091, 4460724.460724461, 5258445.25844526, 14122.914122914126, -14122.914122914126, -7061.457061457063, 4356939.356939358, 3170533.170533171, 2372812.3728123736],
        [9879.934879934877, -9879.934879934877, -4939.967439967439, 4717134.717134717, 5258445.258445258, -1082621.0826210824, -32010.58201058201, 32010.58201058201, 16005.291005291005, 15724053.724053724, 16730158.730158731, -1964590.9645909658, 11253.561253561249, -11253.561253561249, -5626.7806267806245, 4460724.460724461, 4061864.0618640613, 797720.7977207986, 10877.085877085876, -10877.085877085876, -5438.542938542938, 3170533.1705331705, 3569393.5693935696, -797720.7977207982],
        [-23585.67358567358, 23585.67358567358, 11792.83679283679, 3634513.6345136343, -1082621.0826210824, 9434269.434269434, -11518.111518111516, 11518.111518111516, 5759.055759055758, 8264957.264957266, -1964590.964590965, 20482905.982905988, 28612.128612128603, -28612.128612128603, -14306.064306064301, 5258445.258445259, 797720.7977207986, 8921448.921448922, 6491.656491656491, -6491.656491656491, -3245.8282458282456, 2372812.3728123726, -797720.7977207982, 6341066.341066341],
        [-422485.19536019553, -423668.65079365106, 2451.388888888988, 9035.409035409042, 702.0757020757037, 16666.666666666675, -102640.72039072063, -177579.05982906013, 150221.4590964592, 25559.625559625565, 11253.561253561256, 28612.128612128618, 686318.3760683765, 648846.4590964596, 74423.22954822944, 20268.620268620278, -2991.4529914529894, 46520.14652014654, -161192.4603174603, -47598.74847374839, -227096.07753357763, 1912.901912901914, -9879.934879934883, 23585.673585673594],
        [-423668.650793651, -458199.4810744813, 68977.18253968268, -9035.409035409042, -702.0757020757037, -16666.666666666675, -195894.07814407843, -364545.48229548277, 336958.0280830285, -25559.625559625565, -11253.561253561256, -28612.128612128618, 648846.4590964594, 757746.9474969481, -217280.3724053728, -20268.620268620278, 2991.4529914529894, -46520.14652014654, -29283.73015873007, 64998.01587301603, -188654.83821733837, -1912.901912901914, 9879.934879934883, -23585.673585673594],
        [2451.388888889034, 68977.1825396827, -133093.82631257636, -4517.704517704519, -351.0378510378513, -8333.333333333336, 186851.4957264958, 373588.0647130651, -373645.5280830287, -12779.81277981278, -5626.780626780627, -14306.064306064307, 74423.22954822941, -217280.37240537276, 583667.5061050064, -10134.310134310137, 1495.7264957264952, -23260.073260073263, -263726.11416361417, -225284.87484737494, -76928.15170940149, -956.4509564509567, 4939.96743996744, -11792.836792836793],
        [-9035.40903540904, 9035.40903540904, 4517.70451770452, 4356939.356939359, 3170533.1705331714, 2372812.372812374, -27594.627594627593, 27594.627594627593, 13797.313797313796, 7089947.089947093, 4460724.460724462, 5258445.258445262, 20268.620268620274, -20268.620268620274, -10134.310134310137, 14996336.996337002, 9619047.619047621, 10706959.706959711, 16361.416361416364, -16361.416361416364, -8180.708180708182, 6534391.534391535, 4717134.717134718, 3634513.634513636],
        [-702.0757020757017, 702.0757020757017, 351.0378510378508, 3170533.1705331705, 3569393.5693935696, -797720.7977207982, -15323.565323565319, 15323.565323565319, 7661.7826617826595, 4460724.460724461, 4061864.0618640613, 797720.7977207986, -2991.4529914529926, 2991.4529914529926, 1495.7264957264963, 9619047.61904762, 11846153.846153848, -4406593.406593407, 19017.094017094016, -19017.094017094016, -9508.547008547008, 4717134.717134717, 5258445.258445258, -1082621.0826210824],
        [-16666.666666666664, 16666.666666666664, 8333.333333333332, 2372812.3728123726, -797720.7977207982, 6341066.341066341, -24542.124542124533, 24542.124542124533, 12271.062271062267, 5258445.258445259, 797720.7977207986, 8921448.921448922, 46520.14652014652, -46520.14652014652, -23260.07326007326, 10706959.706959706, -4406593.406593407, 30250915.75091575, -5311.355311355312, 5311.355311355312, 2655.677655677656, 3634513.6345136343, -1082621.0826210824, 9434269.434269434],
        [-102640.72039072064, -195894.07814407843, 186851.4957264958, 27594.6275946276, 15323.565323565326, 24542.124542124548, -105024.87789987789, -26843.25396825395, -156278.76984126988, 14122.91412291413, 10877.085877085881, 6491.656491656497, -161192.46031746027, -29283.73015873008, -263726.1141636142, 16361.416361416366, 19017.094017094023, -5311.355311355312, 368858.05860805884, 252021.0622710625, 233153.3882783884, 37769.63776963778, 32010.58201058202, 11518.111518111527],
        [-177579.05982906013, -364545.48229548277, 373588.06471306505, -27594.6275946276, -15323.565323565326, -24542.124542124548, -26843.25396825395, -140739.16361416373, 227707.34126984153, -14122.91412291413, -10877.085877085881, -6491.656491656497, -47598.74847374834, 64998.01587301605, -225284.87484737494, -16361.416361416366, -19017.094017094023, 5311.355311355312, 252021.06227106246, 440286.6300366304, -376010.53113553155, -37769.63776963778, -32010.58201058202, -11518.111518111527],
        [150221.4590964592, 336958.0280830285, -373645.5280830286, -13797.313797313798, -7661.782661782662, -12271.062271062272, -156278.7698412698, 227707.3412698415, -768014.4612332116, -7061.457061457063, -5438.54293854294, -3245.828245828247, -227096.0775335776, -188654.83821733834, -76928.15170940153, -8180.708180708181, -9508.54700854701, 2655.677655677656, 233153.38827838833, -376010.5311355315, 1218588.1410256417, -18884.818884818887, -16005.291005291008, -5759.055759055761],
        [-25559.625559625558, 25559.625559625558, 12779.812779812779, 7089947.089947091, 4460724.460724461, 5258445.25844526, -14122.914122914126, 14122.914122914126, 7061.457061457063, 4356939.356939358, 3170533.170533171, 2372812.3728123736, 1912.901912901913, -1912.901912901913, -956.4509564509565, 6534391.5343915345, 4717134.717134717, 3634513.634513635, 37769.637769637775, -37769.637769637775, -18884.818884818887, 19880341.880341884, 15724053.724053724, 8264957.264957265],
        [-11253.561253561249, 11253.561253561249, 5626.7806267806245, 4460724.460724461, 4061864.0618640613, 797720.7977207986, -10877.085877085876, 10877.085877085876, 5438.542938542938, 3170533.1705331705, 3569393.5693935696, -797720.7977207982, -9879.93487993488, 9879.93487993488, 4939.96743996744, 4717134.717134717, 5258445.258445258, -1082621.0826210824, 32010.58201058201, -32010.58201058201, -16005.291005291005, 15724053.724053724, 16730158.730158731, -1964590.9645909658],
        [-28612.128612128603, 28612.128612128603, 14306.064306064301, 5258445.258445259, 797720.7977207986, 8921448.921448922, -6491.656491656491, 6491.656491656491, 3245.8282458282456, 2372812.3728123726, -797720.7977207982, 6341066.341066341, 23585.673585673583, -23585.673585673583, -11792.836792836792, 3634513.6345136343, -1082621.0826210824, 9434269.434269434, 11518.111518111516, -11518.111518111516, -5759.055759055758, 8264957.264957266, -1964590.964590965, 20482905.982905988],
    ];

    #[test]
    fn inclined_plate_stiffness_matches_pynite() {
        let p = [
            [10.0, 20.0, 30.0],
            [676.6666666666666, 353.3333333333333, 696.6666666666666],
            [943.3333333333333, 886.6666666666665, 163.33333333333337],
            [276.66666666666663, 553.3333333333333, -503.33333333333326],
        ];
        let k = Slab::new(&p, 10.0, 200000.0, 0.3).unwrap().k_global();
        let kmax = PYNITE_K.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        for r in 0..24 {
            for c in 0..24 {
                let (g, w) = (k[r][c], PYNITE_K[r][c]);
                assert!((g - w).abs() <= 1e-9 * w.abs().max(1e-9 * kmax), "K[{r}][{c}] = {g}, PyNite {w}");
            }
        }
    }

    #[test]
    fn rigid_motions_are_free_and_k_is_symmetric() {
        let p = [[0.0, 0.0, 0.0], [1000.0, 0.0, 0.0], [1000.0, 300.0, 0.0], [0.0, 300.0, 0.0]];
        let k = Slab::new(&p, 10.0, 210000.0, 0.3).unwrap().k_global();
        let kmax = k.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        for d in 0..3 {
            let u: [f64; 24] = std::array::from_fn(|r| if r % 6 == d { 1.0 } else { 0.0 });
            for row in &k {
                let f: f64 = row.iter().zip(&u).map(|(a, b)| a * b).sum();
                assert!(f.abs() < 1e-9 * kmax, "translation {d}: {f}");
            }
        }
        let sym = (0..24).all(|r| (0..24).all(|c| (k[r][c] - k[c][r]).abs() <= 1e-9 * kmax));
        assert!(sym);
    }
}
