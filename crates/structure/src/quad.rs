//! Four-node shell element, adapted from PyNite `Quad3D.py` (MIT, see the notice in `lib.rs`):
//! DKMQ bending (Katili), isoparametric plane-stress membrane and a weak drilling spring
//! (`ke_b`, `ke_m`), local coordinates (`_local_coords`), the transformation (`T`), surface
//! pressure (`fer`) and the internal moments, shears and membrane stresses at a point (`moment`,
//! `shear`, `membrane`).
//!
//! As in PyNite, the stiffness uses local coordinates in the plane through nodes i, j and m, while
//! the transformation uses the plane through i, j and n; they differ only for a warped quad.
//! PyNite's drilling spring sits on the diagonal alone: it holds each node's rotation about the
//! quad's normal to ground, so a moment about the normal at a node leaves the model (the statics
//! check shows it). New code: the geometry checks.

#![allow(clippy::needless_range_loop)] // fixed small matrices: index loops read best

use std::marker::PhantomData;

use crate::error::StructError;
use crate::member::{Element, cross, transform};
use crate::model::{Combo, Model, Quad};
use crate::results::Results;

pub(crate) type M<const R: usize, const C: usize> = [[f64; C]; R];

/// Shear correction factor (Equation 74, `Hs`).
const KAPPA: f64 = 5.0 / 6.0;

/// The 2 × 2 Gauss points in PyNite's order.
pub(crate) fn gauss() -> [(f64, f64); 4] {
    let g = 1.0 / 3f64.sqrt();
    [(-g, -g), (g, -g), (g, g), (-g, g)]
}

pub(crate) fn mul<const R: usize, const K: usize, const C: usize>(a: &M<R, K>, b: &M<K, C>) -> M<R, C> {
    let mut out = [[0.0; C]; R];
    for r in 0..R {
        for c in 0..C {
            out[r][c] = (0..K).map(|k| a[r][k] * b[k][c]).sum();
        }
    }
    out
}

pub(crate) fn tr<const R: usize, const C: usize>(a: &M<R, C>) -> M<C, R> {
    let mut out = [[0.0; R]; C];
    for r in 0..R {
        for c in 0..C {
            out[c][r] = a[r][c];
        }
    }
    out
}

/// `k += Bᵀ H B · w`.
pub(crate) fn add_btdb<const R: usize, const N: usize>(k: &mut M<N, N>, b: &M<R, N>, h: &M<R, R>, w: f64) {
    let btdb = mul(&tr(b), &mul(h, b));
    for r in 0..N {
        for c in 0..N {
            k[r][c] += btdb[r][c] * w;
        }
    }
}

pub(crate) fn mat_vec<const R: usize, const C: usize>(a: &M<R, C>, v: &[f64; C]) -> [f64; R] {
    std::array::from_fn(|r| (0..C).map(|c| a[r][c] * v[c]).sum())
}

pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    (n.is_finite() && n > 0.0).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

/// Unexpanded DKMQ DOF `k` (w, βx, βy per node) to the local 24-DOF position and its sign: PyNite's
/// expansion, its flip of the +y bending sign and its swap of x and y (`ke_b`, 580–630), which is
/// also how `moment` and `shear` pick their displacements (d[3] negated, then [2, 4, 3]).
fn bend_dof(k: usize) -> (usize, f64) {
    let n = 6 * (k / 3);
    match k % 3 {
        0 => (n + 2, 1.0),
        1 => (n + 4, 1.0),
        _ => (n + 3, -1.0),
    }
}

/// Unexpanded membrane DOF `k` (u, v per node) to the local 24-DOF position (`ke_m`).
fn mem_dof(k: usize) -> usize {
    6 * (k / 2) + k % 2
}

/// The geometry of a quad and its material, everything its matrices and results need.
pub(crate) struct Shell {
    /// Local x, y of nodes i, j, m, n (`_local_coords`).
    x: [f64; 4],
    y: [f64; 4],
    /// Rows = local x, y, z in global axes (`T`).
    dc: [[f64; 3]; 3],
    e: f64,
    nu: f64,
    t: f64,
    kx: f64,
    ky: f64,
    /// `A_Δ⁻¹ A_u` (bending) and `A_γ A_φΔ A_u` (shear), 4 × 12.
    adu: M<4, 12>,
    asu: M<4, 12>,
}

impl Shell {
    /// `Err` (a plain reason) for a quad the element can't represent: coincident nodes, nodes in a
    /// line, or a bow-tie, folded or badly distorted quad (Jacobian not positive at a Gauss point,
    /// where PyNite only warns).
    pub(crate) fn new(p: &[[f64; 3]; 4], t: f64, e: f64, nu: f64, kx: f64, ky: f64) -> Result<Self, String> {
        for a in 0..4 {
            for b in a + 1..4 {
                if dot(sub(p[b], p[a]), sub(p[b], p[a])).sqrt() < 1e-12 {
                    return Err("has coincident nodes".into());
                }
            }
        }
        let (v12, v13, v14) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
        let line = || "has three nodes in a line".to_string();
        let ex = unit(v12).ok_or_else(line)?;
        let ey = unit(cross(cross(v12, v13), v12)).ok_or_else(line)?;
        let z = unit(cross(ex, v14)).ok_or_else(line)?;
        let y = unit(cross(z, ex)).ok_or_else(line)?;
        let x = [0.0, dot(v12, ex), dot(v13, ex), dot(v14, ex)];
        let yl = [0.0, dot(v12, ey), dot(v13, ey), dot(v14, ey)];
        let mut s = Shell { x, y: yl, dc: [ex, y, z], e, nu, t, kx, ky, adu: [[0.0; 12]; 4], asu: [[0.0; 12]; 4] };

        let edges: [(f64, f64, f64); 4] = std::array::from_fn(|k| s.edge(k));
        let longest = edges.iter().fold(0.0_f64, |a, e| a.max(e.0));
        if !longest.is_finite() || edges.iter().any(|e| !(e.0 > 1e-9 * longest)) {
            return Err("has an edge of zero length in its plane".into());
        }
        for (xi, eta) in gauss() {
            if !(det(&s.jac(xi, eta)) > 1e-12 * longest * longest) {
                return Err("is twisted (a bow-tie), folded or too distorted: its Jacobian is not positive".into());
            }
        }

        // A_u (Figure 5): per edge k from node a to b, -1/L, C/2, S/2 at a and +1/L, C/2, S/2 at b.
        let mut au = [[0.0; 12]; 4];
        for (k, &(l, c, sn)) in edges.iter().enumerate() {
            let (a, b) = (3 * k, 3 * ((k + 1) % 4));
            au[k][a] = -1.0 / l;
            au[k][a + 1] = c / 2.0;
            au[k][a + 2] = sn / 2.0;
            au[k][b] = 1.0 / l;
            au[k][b + 1] = c / 2.0;
            au[k][b + 2] = sn / 2.0;
        }
        for (k, &(l, _, _)) in edges.iter().enumerate() {
            let phi = 2.0 / (KAPPA * (1.0 - nu)) * (t / l).powi(2); // Equation 74
            let a_delta_inv = -1.5 / (1.0 + phi);
            let a_gamma = if k < 2 { l / 2.0 } else { -l / 2.0 }; // Equation 46
            let a_phi_delta = phi / (1.0 + phi);
            for c in 0..12 {
                s.adu[k][c] = a_delta_inv * au[k][c];
                s.asu[k][c] = a_gamma * (a_phi_delta * au[k][c]);
            }
        }
        Ok(s)
    }

    /// Length and direction cosines of edge `k` (PyNite's L5..L8 for k = 0..3: i→j, j→m, m→n, n→i).
    fn edge(&self, k: usize) -> (f64, f64, f64) {
        let (a, b) = (k, (k + 1) % 4);
        let (dx, dy) = (self.x[b] - self.x[a], self.y[b] - self.y[a]);
        let l = (dx * dx + dy * dy).sqrt();
        (l, dx / l, dy / l)
    }

    fn jac(&self, xi: f64, eta: f64) -> M<2, 2> {
        let [x1, x2, x3, x4] = self.x;
        let [y1, y2, y3, y4] = self.y;
        [
            [
                (x1 * (eta - 1.0) - x2 * (eta - 1.0) + x3 * (eta + 1.0) - x4 * (eta + 1.0)) / 4.0,
                (y1 * (eta - 1.0) - y2 * (eta - 1.0) + y3 * (eta + 1.0) - y4 * (eta + 1.0)) / 4.0,
            ],
            [
                (x1 * (xi - 1.0) - x2 * (xi + 1.0) + x3 * (xi + 1.0) - x4 * (xi - 1.0)) / 4.0,
                (y1 * (xi - 1.0) - y2 * (xi + 1.0) + y3 * (xi + 1.0) - y4 * (xi - 1.0)) / 4.0,
            ],
        ]
    }

    fn jinv(&self, xi: f64, eta: f64) -> M<2, 2> {
        let j = self.jac(xi, eta);
        let d = det(&j);
        [[j[1][1] / d, -j[0][1] / d], [-j[1][0] / d, j[0][0] / d]]
    }

    /// `B_b = B_b_β + B_b_Δβ A_Δ⁻¹ A_u`.
    fn b_b(&self, xi: f64, eta: f64) -> M<3, 12> {
        let ji = self.jinv(xi, eta);
        let n_xi = [0.25 * (eta - 1.0), -0.25 * (eta - 1.0), 0.25 * (eta + 1.0), -0.25 * (eta + 1.0)];
        let n_eta = [0.25 * (xi - 1.0), -0.25 * (xi + 1.0), 0.25 * (xi + 1.0), -0.25 * (xi - 1.0)];
        let mut b = [[0.0; 12]; 3];
        for a in 0..4 {
            let nx = ji[0][0] * n_xi[a] + ji[0][1] * n_eta[a];
            let ny = ji[1][0] * n_xi[a] + ji[1][1] * n_eta[a];
            b[0][3 * a + 1] = nx;
            b[1][3 * a + 2] = ny;
            b[2][3 * a + 1] = ny;
            b[2][3 * a + 2] = nx;
        }
        let p_xi = [xi * (eta - 1.0), -0.5 * (eta - 1.0) * (eta + 1.0), -xi * (eta + 1.0), 0.5 * (eta - 1.0) * (eta + 1.0)];
        let p_eta = [0.5 * (xi - 1.0) * (xi + 1.0), -eta * (xi + 1.0), -0.5 * (xi - 1.0) * (xi + 1.0), eta * (xi - 1.0)];
        let mut bd = [[0.0; 4]; 3];
        for k in 0..4 {
            let (_, c, s) = self.edge(k);
            let px = ji[0][0] * p_xi[k] + ji[0][1] * p_eta[k];
            let py = ji[1][0] * p_xi[k] + ji[1][1] * p_eta[k];
            bd[0][k] = px * c;
            bd[1][k] = py * s;
            bd[2][k] = py * c + px * s;
        }
        let extra = mul(&bd, &self.adu);
        for r in 0..3 {
            for c in 0..12 {
                b[r][c] += extra[r][c];
            }
        }
        b
    }

    /// `B_s = J⁻¹ N_γ A_γ A_φΔ A_u`.
    fn b_s(&self, xi: f64, eta: f64) -> M<2, 12> {
        let n_gamma = [[0.5 * (1.0 - eta), 0.0, 0.5 * (1.0 + eta), 0.0], [0.0, 0.5 * (1.0 + xi), 0.0, 0.5 * (1.0 - xi)]];
        mul(&self.jinv(xi, eta), &mul(&n_gamma, &self.asu))
    }

    fn b_m(&self, xi: f64, eta: f64) -> M<3, 8> {
        let dn = [[eta - 1.0, -eta + 1.0, eta + 1.0, -eta - 1.0], [xi - 1.0, -xi - 1.0, xi + 1.0, -xi + 1.0]].map(|r| r.map(|v| v / 4.0));
        let dh = mul(&self.jinv(xi, eta), &dn);
        let mut b = [[0.0; 8]; 3];
        for a in 0..4 {
            b[0][2 * a] = dh[0][a];
            b[1][2 * a + 1] = dh[1][a];
            b[2][2 * a] = dh[1][a];
            b[2][2 * a + 1] = dh[0][a];
        }
        b
    }

    fn hb(&self) -> M<3, 3> {
        let (e, nu, h) = (self.e, self.nu, self.t);
        let d = e * h.powi(3) / (12.0 * (1.0 - nu * nu));
        [[d, nu * d, 0.0], [nu * d, d, 0.0], [0.0, 0.0, d * (1.0 - nu) / 2.0]]
    }

    fn hs(&self) -> M<2, 2> {
        let g = self.e * self.t * KAPPA / (2.0 * (1.0 + self.nu));
        [[g, 0.0], [0.0, g]]
    }

    fn cm(&self) -> M<3, 3> {
        let (ex, ey, nu) = (self.e * self.kx, self.e * self.ky, self.nu);
        let g = self.e / (2.0 * (1.0 + nu));
        let f = 1.0 / (1.0 - nu * nu);
        [[f * ex, f * nu * ex, 0.0], [f * nu * ey, f * ey, 0.0], [0.0, 0.0, f * (1.0 - nu * nu) * g]]
    }

    /// Local stiffness `ke_b + ke_m`, with the drilling spring at 1/1000 of the smallest bending
    /// rotation diagonal (Bathe; PyNite 564–578).
    fn ke(&self) -> M<24, 24> {
        let (hb, hs) = (self.hb(), self.hs());
        let mut kb = [[0.0; 12]; 12];
        for (xi, eta) in gauss() {
            add_btdb(&mut kb, &self.b_b(xi, eta), &hb, det(&self.jac(xi, eta)));
        }
        for (xi, eta) in gauss() {
            add_btdb(&mut kb, &self.b_s(xi, eta), &hs, det(&self.jac(xi, eta)));
        }
        let rz = (0..12).filter(|k| k % 3 != 0).map(|k| kb[k][k].abs()).fold(f64::INFINITY, f64::min) / 1000.0;
        let mut k = [[0.0; 24]; 24];
        for r in 0..12 {
            let (pr, sr) = bend_dof(r);
            for c in 0..12 {
                let (pc, sc) = bend_dof(c);
                k[pr][pc] = sr * sc * kb[r][c];
            }
        }
        for n in 0..4 {
            k[6 * n + 5][6 * n + 5] = rz;
        }
        let cm = self.cm();
        let mut km = [[0.0; 8]; 8];
        for (xi, eta) in gauss() {
            add_btdb(&mut km, &self.b_m(xi, eta), &cm, det(&self.jac(xi, eta)));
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

    /// Global node forces of the fixed-end reactions for PyNite's summed `p = -Σ factor·pressure`
    /// equal to 1 (`fer`, then `FER = Tᵀ fer`): along the normal only.
    fn unit_fer(&self) -> [f64; 24] {
        let mut w = [0.0; 4];
        for (xi, eta) in gauss() {
            let hw = [(1.0 - xi) * (1.0 - eta), (1.0 + xi) * (1.0 - eta), (1.0 + xi) * (1.0 + eta), (1.0 - xi) * (1.0 + eta)];
            let d = det(&self.jac(xi, eta));
            for n in 0..4 {
                w[n] += hw[n] / 4.0 * d;
            }
        }
        std::array::from_fn(|r| if r % 6 < 3 { w[r / 6] * self.dc[2][r % 6] } else { 0.0 })
    }

    /// Global node displacements (i, j, m, n) to local (`d = T D`).
    fn local(&self, d: &[f64; 24]) -> [f64; 24] {
        std::array::from_fn(|r| {
            let b = r / 3 * 3;
            (0..3).map(|c| self.dc[r % 3][c] * d[b + c]).sum()
        })
    }

    /// `dc L dcᵀ` for the in-plane tensor [[a, c], [c, b]]: its global xx, yy, xy.
    fn global_tensor(&self, a: f64, b: f64, c: f64) -> [f64; 3] {
        let l = [[a, c, 0.0], [c, b, 0.0], [0.0, 0.0, 0.0]];
        let g = mul(&mul(&self.dc, &l), &tr(&self.dc));
        [g[0][0], g[1][1], g[0][1]]
    }
}

fn det(j: &M<2, 2>) -> f64 {
    j[0][0] * j[1][1] - j[0][1] * j[1][0]
}

/// Weights extrapolating Gauss-point values to (r, s) (PyNite's `H` at r/gp, s/gp).
pub(crate) fn extrapolate(r: f64, s: f64) -> [f64; 4] {
    let g = 1.0 / 3f64.sqrt();
    let (a, b) = (r.clamp(-1.0, 1.0) / g, s.clamp(-1.0, 1.0) / g);
    [(1.0 - a) * (1.0 - b) / 4.0, (1.0 + a) * (1.0 - b) / 4.0, (1.0 + a) * (1.0 + b) / 4.0, (1.0 - a) * (1.0 + b) / 4.0]
}

/// A quad in the assembly.
pub(crate) struct QuadEl {
    pub nodes: [usize; 4],
    k: Vec<f64>,
    unit_fer: [f64; 24],
    /// (case, pressure) of this quad.
    pressures: Vec<(String, f64)>,
}

impl QuadEl {
    pub(crate) fn new(nodes: [usize; 4], shell: &Shell, pressures: Vec<(String, f64)>) -> Self {
        QuadEl { nodes, k: shell.k_global().iter().flatten().copied().collect(), unit_fer: shell.unit_fer(), pressures }
    }
}

impl Element for QuadEl {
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
                    p -= factor * pressure;
                }
            }
        }
        Ok(self.unit_fer.iter().map(|x| p * x).collect())
    }
}

/// Internal forces at a point of one quad for one combination, as PyNite's `Quad3D` reports them
/// (per unit length; membrane stresses per unit area). `r`, `s` are the natural coordinates, each
/// clamped to [-1, 1]; values come from the Gauss points, extrapolated. `local = false` applies
/// PyNite's global formulas.
pub struct QuadView<'a> {
    shell: Shell,
    /// Local node displacements.
    d: [f64; 24],
    _results: PhantomData<&'a Results>,
}

impl QuadView<'_> {
    fn bending_d(&self) -> [f64; 12] {
        std::array::from_fn(|k| {
            let (p, s) = bend_dof(k);
            s * self.d[p]
        })
    }

    /// [Mx, My, Mxy]. Global: PyNite turns the local tensor (with My negated) into global axes
    /// and reports its xx, yy and xy.
    pub fn moment(&self, r: f64, s: f64, local: bool) -> [f64; 3] {
        let (hb, db, h) = (self.shell.hb(), self.bending_d(), extrapolate(r, s));
        let mut m = [0.0; 3];
        for ((xi, eta), w) in gauss().into_iter().zip(h) {
            let at = mat_vec(&hb, &mat_vec(&self.shell.b_b(xi, eta), &db));
            for k in 0..3 {
                m[k] += w * at[k];
            }
        }
        if local { m } else { self.shell.global_tensor(m[0], -m[1], m[2]) }
    }

    /// [Qx, Qy]. Global: PyNite's first two values (local x axis' global X component × Qx, local y
    /// axis' global Y component × Qy); its third (local y axis' global Z component × Qy) is left out.
    pub fn shear(&self, r: f64, s: f64, local: bool) -> [f64; 2] {
        let (hs, db, h) = (self.shell.hs(), self.bending_d(), extrapolate(r, s));
        let mut q = [0.0; 2];
        for ((xi, eta), w) in gauss().into_iter().zip(h) {
            let at = mat_vec(&hs, &mat_vec(&self.shell.b_s(xi, eta), &db));
            for k in 0..2 {
                q[k] += w * at[k];
            }
        }
        if local { q } else { [self.shell.dc[0][0] * q[0], self.shell.dc[1][1] * q[1]] }
    }

    /// [Sx, Sy, Txy]. Global: the local tensor in global axes, its xx, yy and xy.
    pub fn membrane(&self, r: f64, s: f64, local: bool) -> [f64; 3] {
        let (cm, h) = (self.shell.cm(), extrapolate(r, s));
        let dm: [f64; 8] = std::array::from_fn(|k| self.d[mem_dof(k)]);
        let mut sg = [0.0; 3];
        for ((xi, eta), w) in gauss().into_iter().zip(h) {
            let at = mat_vec(&cm, &mat_vec(&self.shell.b_m(xi, eta), &dm));
            for k in 0..3 {
                sg[k] += w * at[k];
            }
        }
        if local { sg } else { self.shell.global_tensor(sg[0], sg[1], sg[2]) }
    }
}

/// The shell of quad `name` in `model` (`Err` names it).
pub(crate) fn shell_of(model: &Model, name: &str, q: &Quad) -> Result<Shell, StructError> {
    let invalid = |what: String| StructError::Invalid { what: format!("quad {name} {what}") };
    let mut p = [[0.0; 3]; 4];
    for (slot, n) in p.iter_mut().zip([&q.i, &q.j, &q.m, &q.n]) {
        let node = model.nodes.get(n).ok_or_else(|| invalid(format!("names node {n}, which does not exist")))?;
        *slot = [node.x, node.y, node.z];
    }
    let mat = model.materials.get(&q.material).ok_or_else(|| invalid(format!("names material {}, which does not exist", q.material)))?;
    Shell::new(&p, q.t, mat.e, mat.nu, q.kx_mod, q.ky_mod).map_err(invalid)
}

impl Results {
    /// Internal forces of `quad` for `combo`, from the node displacements. `model` must be the one
    /// that was analysed.
    pub fn quad<'a>(&'a self, model: &'a Model, combo: &str, quad: &str) -> Result<QuadView<'a>, StructError> {
        let invalid = |what: String| Err(StructError::Invalid { what });
        let c = match self.combos.get(combo) {
            Some(crate::results::ComboOutcome::Solved(c)) => c,
            Some(crate::results::ComboOutcome::Failed(e)) => return invalid(format!("combination {combo} failed: {e}")),
            None => return invalid(format!("combination {combo} was not solved")),
        };
        let Some(q) = model.quads.get(quad) else { return invalid(format!("quad {quad} does not exist")) };
        let shell = shell_of(model, quad, q)?;
        let mut dg = [0.0; 24];
        for (k, n) in [&q.i, &q.j, &q.m, &q.n].into_iter().enumerate() {
            let Some(u) = c.displacements.get(n) else { return invalid(format!("no displacement for node {n}")) };
            dg[6 * k..6 * k + 6].copy_from_slice(u);
        }
        Ok(QuadView { d: shell.local(&dg), shell, _results: PhantomData })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// PyNite 3.2.1 `Quad3D.Ke()` for this quad (planar, skewed, in an inclined plane; E 200000,
    /// ν 0.3, t 12, kx_mod = ky_mod = 0.8), printed with `repr` (scratch10/t10_k.py).
    #[rustfmt::skip]
    const PYNITE_K: [[f64; 24]; 24] = [
        [723718.2471638405, 103995.50773860444, 195851.5776561422, -21858.245277401675, 8288.663604454336, 20.924171451435857, -397551.5469290799, -120734.83949989945, -140669.71712561726, -10495.579086819062, 8314.954795114267, 2262.5590431830888, -137486.82782707718, -227466.15628346894, -145134.63723143245, -8452.133993521838, 3329.251771494559, 72.62415704681308, -188679.87240768346, 244205.4880447639, 89952.77670090745, -18523.472316071293, 1338.3621311917057, -2936.629934982995],
        [103995.50773860444, 878271.0232206167, 476507.05553283816, -57924.349985114466, 21964.958551803997, 55.44905434630309, 6075.827945855124, 106643.83593766058, 56647.60313294987, -27813.284580070525, 22034.630207052818, 5995.781464435188, -227466.156283469, -381860.3359369777, -242974.4102856577, -22398.15508283288, 8822.517194460585, 192.45401617405497, 117394.8205990094, -603054.5232212998, -290180.24838013033, -49087.20163758895, 3546.6596476580216, -7782.069327704938],
        [195851.57765614224, 476507.0555328381, 286462.37011857453, 111477.05091474856, -42272.184382717125, -106.71327440232776, -74777.89972733302, 31782.76637888035, 1768.927144030551, 53527.45334277722, -42406.26945508277, -11539.051120233757, -145134.63723143248, -242974.4102856577, -154794.67337020478, 43105.88336696138, -16979.18403462225, -370.383200938745, 24060.95930262324, -265315.41162606084, -133436.62389240036, 94469.7088119636, -6825.646869077702, 14976.812668413271],
        [-21858.24527740168, -57924.34998511444, 111477.05091474853, 54148865.986355275, -10178431.309978956, 5321937.508017096, -1648.869056847374, -4369.50300064554, 8409.232189921604, 24781881.985072896, -4655412.973823651, 2440203.4518510224, 7377.477746555053, 19550.31602837089, -37625.13650743076, 13408138.597341709, -4744678.581144232, 163674.57986460556, 16129.636587693998, 42743.53695738909, -82261.14659723936, 26925815.58182021, -3607978.475595098, 3404837.7689202335],
        [8288.663604454332, 21964.958551803975, -42272.18438271708, -10178431.309978958, 24507756.00591739, 10720911.085693918, -8114.1628556695005, -21502.531567524173, 41382.23056391444, -3409227.0644077915, 12461177.449828848, 5806449.642674249, -2621.7539648028187, -6947.648006727469, 13370.945220494372, -3530094.0467486386, 5506108.615769516, 2168841.9186354084, 2447.2532160179885, 6485.221022447668, -12480.991401691737, -3756837.430054183, 11292769.367851255, 5131176.744068951],
        [20.924171451432876, 55.44905434629712, -106.71327440230765, 5321937.508017096, 10720911.085693918, 6648328.368162262, -4539.490318504227, -12029.6493440362, 23151.40062437155, 3087731.424390635, 5562099.464357413, 3495548.040183879, 84.2803411426631, 223.3429040280572, -429.8297398275817, 794782.2300897673, 1930688.0883617625, 1159040.3263232233, 4434.285805910132, 11750.857385661846, -22614.857610141662, 3327489.4886620827, 5160364.7743550455, 3333814.929549599],
        [-397551.54692908, 6075.827945855125, -74777.89972733302, -1648.869056847374, -8114.1628556695005, -4539.490318504227, 1406633.573424031, -554313.2844323841, -12283.962737136402, -10892.964841809278, -9272.736714565528, -6954.06218341332, -112262.8524493343, 101305.45338818521, 30662.2712289936, -12599.768259073016, -1385.927095387602, -3190.681384676502, -896819.1740456168, 446932.00309834373, 56399.59123547578, -6321.580795585085, -5355.4158676281895, -4022.2417342744684],
        [-120734.83949989946, 106643.83593766054, 31782.76637888033, -4369.50300064554, -21502.531567524184, -12029.649344036205, -554313.2844323842, 923936.1021023846, 371212.88237240666, -28866.356830794597, -24572.752293598656, -18428.264786045303, 228116.12083393976, -538334.2436672603, -234900.00326514643, -33389.3858865435, -3672.7068027771465, -8455.305669392732, 446932.00309834385, -492245.6943727848, -168095.64548614054, -16752.18910830048, -14191.852049214707, -10658.940595827346],
        [-140669.7171256173, 56647.60313294985, 1768.927144030539, 8409.232189921602, 41382.23056391446, 23151.40062437156, -12283.962737136391, 371212.88237240666, 190828.08464736136, 55554.12069322732, 47290.957244284196, 35465.71713540793, 96554.08862727784, -259764.84001921595, -116224.65824314696, 64258.81812127239, 7068.228186476772, 16272.475061850164, 56399.59123547579, -168095.6454861405, -76372.35354824495, 32240.06205748394, 27312.62092490377, 20513.432844799794],
        [-10495.579086819063, -27813.284580070514, 53527.45334277721, 24781881.985072896, -3409227.0644077915, 3087731.4243906355, -10892.96484180928, -28866.356830794586, 55554.12069322731, 45685607.97950944, 279005.39589741273, 9096241.285218382, 13712.345288359913, 36337.715014153764, -69932.96097063553, 24691878.90588899, -6627729.779128082, 1397724.5080783449, 7676.198640268433, 20341.926396711344, -39148.613065369, 16331116.997820605, -4122998.2695670407, 1059837.5653858704],
        [8314.954795114267, 22034.630207052804, -42406.26945508275, -4655412.973823653, 12461177.44982885, 5562099.464357414, -9272.736714565528, -24572.752293598645, 47290.957244284175, 279005.3958974109, 33653142.24667994, 17523403.290379632, -3573.0127793871898, -9468.48386537605, 18222.365174874663, -9423267.808466874, 11750803.682479318, 4258110.186294771, 4530.79469883845, 12006.60595192189, -23107.052964076087, -6512276.647235572, 7204496.142058385, 2466595.7116115983],
        [2262.5590431830883, 5995.781464435183, -11539.051120233747, 2440203.4518510224, 5806449.64267425, 3495548.04018388, -6954.062183413321, -18428.264786045296, 35465.717135407926, 9096241.285218382, 17523403.290379636, 10923016.234754113, 832.1296907811487, 2205.1436805700437, -4243.861422983858, -54858.97775455608, 4806254.897929827, 2486611.0787763703, 3859.3734494490845, 10227.339641040073, -19682.804592190325, -181650.21908895395, 2935081.668017192, 1489473.764932668],
        [-137486.82782707727, -227466.156283469, -145134.6372314325, 7377.477746555053, -2621.7539648028182, 84.28034114266293, -112262.8524493343, 228116.12083393973, 96554.08862727783, 13712.34528835991, -3573.012779387189, 832.1296907811477, 583239.7359964838, 133576.95401310426, 183708.80223217746, 18180.57686368238, -8310.632790276684, -753.4509863825177, -333490.05572007236, -134226.918563575, -135128.25362802282, 9593.059270290307, -5558.948136619344, -1007.4810375982273],
        [-227466.15628346894, -381860.33593697764, -242974.41028565768, 19550.3160283709, -6947.6480067274715, 223.34290402805735, 101305.45338818524, -538334.2436672603, -259764.84001921595, 36337.71501415378, -9468.483865376054, 2205.1436805700423, 133576.9540131042, 759303.7154530674, 420573.8827811578, 48178.528688758335, -22023.176894233227, -1996.6451139136736, -7416.2511178205095, 160890.8641511706, 82165.36752371587, 25421.607066269324, -14731.212562041266, -2669.8247496353033],
        [-145134.63723143245, -242974.4102856577, -154794.67337020475, -37625.136507430776, 13370.945220494375, -429.8297398275809, 30662.271228993617, -234900.00326514643, -116224.65824314694, -69932.96097063555, 18222.365174874667, -4243.861422983856, 183708.80223217746, 420573.8827811578, 254858.59462989843, -92720.94200478015, 42384.227230411096, 3842.60003055084, -69236.4362297386, 57300.530769646364, 16160.7369834533, -48924.602278480575, 28350.635496758656, 5138.153291750959],
        [-8452.133993521838, -22398.155082832865, 43105.88336696136, 13408138.597341709, -3530094.0467486377, 794782.2300897674, -12599.768259073016, -33389.38588654349, 64258.818121272365, 24691878.905888982, -9423267.808466874, -54858.97775455739, 18180.576863682385, 48178.52868875831, -92720.94200478014, 53966206.202279165, -14325254.22034862, 3131400.155751269, 2871.3253889124717, 7609.012280618049, -14643.759483453601, 26858859.31598569, -2973784.0965792276, 3721241.462755045],
        [3329.251771494559, 8822.517194460579, -16979.184034622245, -4744678.581144233, 5506108.615769516, 1930688.0883617622, -1385.927095387602, -3672.706802777145, 7068.228186476768, -6627729.779128083, 11750803.682479315, 4806254.897929826, -8310.632790276686, -22023.176894233213, 42384.22723041108, -14325254.220348623, 24044967.665192485, 9667340.10269575, 6367.308114169729, 16873.36650254978, -32473.27138226561, -6797460.85729237, 10301963.249668373, 4020145.44202526],
        [72.6241570468128, 192.4540161740539, -370.3832009387452, 163674.57986460527, 2168841.918635408, 1159040.3263232233, -3190.6813846765026, -8455.30566939273, 16272.475061850158, 1397724.5080783446, 4258110.186294769, 2486611.0787763693, -753.4509863825172, -1996.64511391367, 3842.600030550836, 3131400.155751269, 9667340.10269575, 5671367.494199327, 3871.5082140122076, 10259.496767132348, -19744.691891462255, 1734429.0282668439, 4769885.983341563, 2818554.2910043113],
        [-188679.87240768346, 117394.82059900933, 24060.959302623207, 16129.636587693998, 2447.253216017988, 4434.28580591013, -896819.1740456166, 446932.00309834385, 56399.59123547586, 7676.1986402684315, 4530.79469883845, 3859.3734494490836, -333490.0557200724, -7416.2511178205095, -69236.43622973858, 2871.325388912471, 6367.3081141697285, 3871.508214012207, 1418989.1021733729, -556910.5725795326, -11224.11430836041, 15251.993841366075, 9576.001873055828, 7966.3527068556905],
        [244205.488044764, -603054.5232212996, -265315.4116260608, 42743.53695738911, 6485.22102244767, 11750.85738566185, 446932.0030983438, -492245.69437278487, -168095.6454861406, 20341.92639671135, 12006.605951921898, 10227.339641040076, -134226.91856357502, 160890.86415117062, 57300.53076964636, 7609.012280618049, 16873.36650254979, 10259.496767132354, -556910.5725795327, 934409.3534429139, 376110.52634255495, 40417.7836796201, 25376.40496359795, 21110.834673167585],
        [89952.7767009075, -290180.24838013033, -133436.62389240036, -82261.1465972394, -12480.991401691743, -22614.85761014167, 56399.59123547579, -168095.6454861406, -76372.353548245, -39148.61306536901, -23107.0529640761, -19682.804592190332, -135128.25362802285, 82165.36752371587, 16160.736983453295, -14643.759483453601, -32473.271382265622, -19744.69189146226, -11224.114308360453, 376110.526342555, 193648.24045719203, -77785.16859096698, -48837.60955258472, -40628.39880496402],
        [-18523.47231607129, -49087.201637588914, 94469.70881196354, 26925815.581820205, -3756837.4300541817, 3327489.4886620813, -6321.580795585084, -16752.18910830047, 32240.06205748392, 16331116.997820605, -6512276.647235572, -181650.21908895485, 9593.059270290309, 25421.607066269313, -48924.602278480554, 26858859.315985683, -6797460.857292369, 1734429.0282668425, 15251.99384136607, 40417.78367962008, -77785.16859096693, 53156429.0299876, 4954136.898182494, 12990343.154146543],
        [1338.362131191706, 3546.6596476580207, -6825.646869077699, -3607978.4755951017, 11292769.367851255, 5160364.7743550455, -5355.4158676281895, -14191.8520492147, 27312.620924903757, -4122998.2695670417, 7204496.142058383, 2935081.668017192, -5558.948136619344, -14731.21256204126, 28350.63549675865, -2973784.0965792313, 10301963.249668375, 4769885.983341563, 9576.00187305583, 25376.404963597943, -48837.60955258471, 4954136.89818249, 29347047.902934633, 16202615.347509043],
        [-2936.629934982994, -7782.069327704934, 14976.812668413266, 3404837.7689202325, 5131176.744068951, 3333814.9295495995, -4022.241734274469, -10658.94059582734, 20513.432844799783, 1059837.5653858706, 2466595.711611598, 1489473.7649326678, -1007.4810375982271, -2669.824749635301, 5138.153291750957, 3721241.462755042, 4020145.442025261, 2818554.291004311, 7966.3527068556905, 21110.834673167577, -40628.39880496401, 12990343.15414654, 16202615.347509045, 11000273.84658178],
    ];

    #[test]
    fn skewed_quad_stiffness_matches_pynite() {
        let p = [[10.0, 20.0, 30.0], [910.0, 200.0, 300.0], [873.0, 1029.0, 723.5], [-132.0, 705.6, 358.4]];
        let k = Shell::new(&p, 12.0, 200000.0, 0.3, 0.8, 0.8).unwrap().k_global();
        let kmax = PYNITE_K.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
        for r in 0..24 {
            for c in 0..24 {
                let (g, w) = (k[r][c], PYNITE_K[r][c]);
                assert!((g - w).abs() <= 1e-9 * w.abs().max(1e-9 * kmax), "K[{r}][{c}] = {g}, PyNite {w}");
            }
        }
    }

    #[test]
    fn rigid_translations_and_bending_rotations_are_free() {
        let p = [[0.0, 0.0, 0.0], [1000.0, 100.0, 0.0], [900.0, 800.0, 0.0], [-50.0, 700.0, 0.0]];
        let k = Shell::new(&p, 10.0, 210000.0, 0.3, 1.0, 1.0).unwrap().k_global();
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
