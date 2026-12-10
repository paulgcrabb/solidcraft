//! Pushover analysis: plastic hinges at member piece ends under a load pushed in steps, adapted from
//! PyNite `FEModel3D.py` (`analyze_pushover`, `Km`), `Analysis.py` (`_pushover_step`,
//! `_load_step_ratio`), `Member3D.py` (`km`, `lamb`, the pushover branch of `f`) and `Section.py`
//! (`SteelSection.Phi`, `G`); MIT, see the notice in `lib.rs`. The method is the elastic-plastic
//! hinge analysis of McGuire, Gallagher & Ziemian, *Matrix Structural Analysis* (2nd edition),
//! chapters 10 and 12, with the yield surface of their equation 10.18 (Orbison's, fitted to
//! wide-flange I-sections).
//!
//! PyNite 3.2.1's version stops with an error on a propped cantilever or a fixed beam loaded either
//! way, so this port fixes it (see `docs/structural-solver.md`, differences):
//! - the yield-surface gradient keeps the signs of the forces (PyNite takes absolute values, so a
//!   negative moment flows the wrong way and reads as unloading);
//! - an unloading hinge is accepted once it is marked elastic (PyNite reruns the step for as long as
//!   it unloads, which is until `max_iter` runs out);
//! - the step fraction that reaches the surface is found by bisection along the signed force path
//!   (PyNite's regula falsi takes absolute values and restarts from 1, and can fail);
//! - an end within 1e-8 of the surface is plastic, the same band the step cut uses (PyNite calls it
//!   elastic below exactly 1);
//! - the axial force for P-Delta is (f_j − f_i)/2 (PyNite drops the /2, doubling it);
//! - enforced displacements are applied once, with the primary loads (PyNite adds them again on
//!   every trial);
//! - a mechanism ends the push with its load factor, not an error.
//!
//! New safeguard: no plastic end may drift further than Φ = 1.01 outside the surface (about 0.5% over
//! its capacity). A step that would take one there is cut back, and when less than a millionth of a
//! step fits, the push ends as a mechanism. The push also ends as a mechanism when a step's
//! displacement per unit push is over 10 000 times the first step's: such hinges leave a small
//! stiffness from the members' axial compatibility, not a zero pivot. Hinges whose plastic flow cannot all follow the frame's motion (axial force with
//! moment, or biaxial bending) leave a stiffness of round-off size rather than an exact zero pivot,
//! and without this the push ran on with forces far outside the surface and huge displacements.
//!
//! New code: the `steps` count, the control limit as a stop, the load-factor curve and the hinge
//! list in place of PyNite's trace callables.

#![allow(clippy::needless_range_loop)] // fixed 12×12 matrices: index loops read best

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::analysis::{Linear, Loads, all_finite, at, collect, combo_loads, load_cases, prepare, release_holds, solve_one, to_local};
use crate::assemble::{Assembly, Kind, Slack};
use crate::error::StructError;
use crate::fer::member_fer;
use crate::member::{Mat12, MemberGeom, cross, local_k, local_kg, to_nodes};
use crate::model::*;
use crate::results::{ComboOutcome, ComboResults, Results};

/// Most load steps one push may take.
pub const MAX_STEPS: usize = 10_000;
/// Most retries one load step may take.
pub const MAX_RETRIES: u32 = 1_000;
/// |Φ − 1| within this is on the yield surface (`_load_step_ratio`'s `isclose` band).
const ON_SURFACE: f64 = 1e-8;
/// A step that reaches the surface at this fraction or later is taken whole (`round(tau, 3) < 1`).
const TAU_ACCEPT: f64 = 0.9995;
/// A load step is complete at this fraction (`round(cumulative_fraction, 4) == 1`).
const FULL_STEP: f64 = 0.99995;
/// No plastic end may go further outside the yield surface than Φ = 1 + DRIFT (about 0.5% over its
/// capacity); a step that would take one there is cut back. New: PyNite has no such check.
const DRIFT: f64 = 1e-2;
/// A step cut below this fraction and still drifting means the stiffness left is round-off: the
/// hinges have made a mechanism that the factor's zero-pivot test did not see.
const MIN_RATIO: f64 = 1e-6;
/// A step whose displacement per unit push is more than this many times the first step's ends the
/// push as a mechanism: the stiffness left is under 1/10 000 of the initial. New: hinges whose plastic
/// flow cannot all follow the frame's motion leave a small stiffness (from the members' axial
/// compatibility), not a zero pivot, so the factor alone does not see the collapse.
const FLEX_LIMIT: f64 = 1e4;

/// Stop the push once `|displacement| ≥ |limit|` at a node.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Control {
    pub node: String,
    /// DX DY DZ RX RY RZ = 0..6, global.
    pub dof: Dof,
    pub limit: f64,
}

/// What [`pushover`] needs besides the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PushoverSettings {
    /// The combination pushed: its loads, 0 to 1 times, in `steps` equal steps. Every other
    /// combination (or those `combo_tags` selects) is a primary one, applied first, elastically.
    pub push_combo: String,
    /// 1..=[`MAX_STEPS`].
    pub steps: usize,
    /// Retries allowed in one step (cut back to a hinge, or a hinge's unloading changed),
    /// 1..=[`MAX_RETRIES`] (PyNite's `max_iter`, 30 by default).
    pub max_retries: u32,
    /// Geometric stiffness in the primary solve and every step.
    pub p_delta: bool,
    pub control: Option<Control>,
    pub combo_tags: Option<Vec<String>>,
    pub hold_loose_rotations: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum PushStatus {
    /// The whole push was applied.
    Completed,
    /// The control displacement reached its limit.
    ControlLimit,
    /// The hinges made a mechanism (with P-Delta, or the frame reached a stability limit): the
    /// structure takes no more load. `PushCurve::load_factor` is the collapse load factor.
    Mechanism,
}

/// One point of the push, after the primary loads plus `load_factor` × the push.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PushPoint {
    pub load_factor: f64,
    /// The control displacement, if one was given.
    pub control: Option<f64>,
}

/// A hinge forming at a member piece end.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Hinge {
    pub member: String,
    /// Along the member's flexible length.
    pub x: f64,
    /// The load step it formed in (1-based).
    pub step: usize,
    pub load_factor: f64,
}

/// The push of one primary combination.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PushCurve {
    pub status: PushStatus,
    /// The push applied in the final state.
    pub load_factor: f64,
    /// From the primary loads alone (0), after every step, and at the collapse.
    pub points: Vec<PushPoint>,
    /// In the order they formed.
    pub hinges: Vec<Hinge>,
}

/// Everything [`pushover`] found: per primary combination the final state in `results` (its
/// member views see the primary loads plus the final push) and the push in `curves`.
#[derive(Clone, Debug, PartialEq)]
pub struct Pushover {
    pub results: Results,
    pub curves: BTreeMap<String, PushCurve>,
}

fn invalid<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

impl PushoverSettings {
    pub fn validate(&self) -> Result<(), StructError> {
        if !(1..=MAX_STEPS).contains(&self.steps) {
            return invalid(format!("steps must be 1 to {MAX_STEPS}"));
        }
        if !(1..=MAX_RETRIES).contains(&self.max_retries) {
            return invalid(format!("max_retries must be 1 to {MAX_RETRIES}"));
        }
        if let Some(c) = &self.control {
            if c.dof >= 6 {
                return invalid("control dof must be 0 to 5".into());
            }
            if !(c.limit.is_finite() && c.limit != 0.0) {
                return invalid("control limit must be a finite number other than zero".into());
            }
        }
        Ok(())
    }
}

/// Plastic capacities fy·A, fy·Zy, fy·Zz.
#[derive(Clone, Copy)]
struct Capacity {
    py: f64,
    mpy: f64,
    mpz: f64,
}

impl Capacity {
    /// `SteelSection.Phi` (eq. 10.18): below 1 elastic.
    fn phi(&self, fx: f64, my: f64, mz: f64) -> f64 {
        let (p, a, b) = (fx / self.py, my / self.mpy, mz / self.mpz);
        let (p2, a2, b2) = (p * p, a * a, b * b);
        p2 + b2 + a2 * a2 + 3.5 * p2 * b2 + 3.0 * p2 * p2 * p2 * a2 + 4.5 * b2 * b2 * a2
    }

    /// ∂Φ/∂(fx, my, mz), keeping the signs (PyNite's `G` uses absolute values).
    fn grad(&self, fx: f64, my: f64, mz: f64) -> [f64; 3] {
        let (p, a, b) = (fx / self.py, my / self.mpy, mz / self.mpz);
        let (p2, a2, b2) = (p * p, a * a, b * b);
        [
            (2.0 * p + 7.0 * p * b2 + 18.0 * p2 * p2 * p * a2) / self.py,
            (4.0 * a2 * a + 6.0 * p2 * p2 * p2 * a + 9.0 * b2 * b2 * a) / self.mpy,
            (2.0 * b + 7.0 * p2 * b + 18.0 * b2 * b * a2) / self.mpz,
        ]
    }
}

/// End `e`'s (fx, my, mz) from a local end-force vector.
fn end(f: &[f64; 12], e: usize) -> (f64, f64, f64) {
    let b = 6 * e;
    (f[b], f[b + 4], f[b + 5])
}

/// A member piece during the push.
struct Piece {
    part: usize,
    member: String,
    x0: f64,
    nodes: [usize; 2],
    geom: MemberGeom,
    offsets: [[f64; 3]; 2],
    /// Local, condensed: elastic and unit geometric stiffness.
    ke: Mat12,
    kg1: Mat12,
    cap: Capacity,
    /// Local fixed-end reactions of the whole push.
    fer_push: [f64; 12],
    /// Accepted local end forces (PyNite's `f_nonlin`).
    f: [f64; 12],
    /// Ends unloading elastically (PyNite's `i_reversal`, `j_reversal`).
    reversed: [bool; 2],
    /// Ends that were plastic at the last accepted state.
    plastic: [bool; 2],
}

impl Piece {
    fn on_surface(&self, e: usize) -> bool {
        let (fx, my, mz) = end(&self.f, e);
        self.cap.phi(fx, my, mz) >= 1.0 - ON_SURFACE
    }

    /// `ke`, plus the geometric stiffness for the mean axial force (tension positive) with P-Delta.
    fn keg(&self, p_delta: bool) -> Mat12 {
        let mut k = self.ke;
        if p_delta {
            let p = (self.f[6] - self.f[0]) / 2.0;
            for r in 0..12 {
                for c in 0..12 {
                    k[r][c] += p * self.kg1[r][c];
                }
            }
        }
        k
    }

    /// The two gradient columns of G (zero at an elastic end).
    fn gradients(&self) -> [[f64; 12]; 2] {
        let mut g = [[0.0; 12]; 2];
        for e in 0..2 {
            if self.on_surface(e) {
                let (fx, my, mz) = end(&self.f, e);
                let d = self.cap.grad(fx, my, mz);
                g[e][6 * e] = d[0];
                g[e][6 * e + 4] = d[1];
                g[e][6 * e + 5] = d[2];
            }
        }
        g
    }

    /// Local displacements of the flexible ends from a full global vector.
    fn local_disp(&self, asm: &Assembly, d: &[f64]) -> [f64; 12] {
        let mut g = [0.0; 12];
        for e in 0..2 {
            let n = self.nodes[e];
            let u: Vec<f64> = (0..6).map(|k| at(d, asm.map.dof(n, k))).collect();
            let o = cross([u[3], u[4], u[5]], self.offsets[e]);
            for k in 0..3 {
                g[6 * e + k] = u[k] + o[k];
                g[6 * e + 3 + k] = u[3 + k];
            }
        }
        to_local(&self.geom.t, &g)
    }

    /// Node forces (global, at the nodes) of the accepted end forces: Tᵀ f, then moment += o × F.
    fn node_forces(&self) -> Vec<f64> {
        let t = &self.geom.t;
        let mut g = [0.0; 12];
        for r in 0..12 {
            let (b, c) = (r / 3 * 3, r % 3);
            g[r] = (0..3).map(|q| t[q][c] * self.f[b + q]).sum();
        }
        for e in 0..2 {
            let b = 6 * e;
            let m = cross(self.offsets[e], [g[b], g[b + 1], g[b + 2]]);
            for q in 0..3 {
                g[b + 3 + q] += m[q];
            }
        }
        g.to_vec()
    }

    /// The fraction of `df` (scaled for the drift's growth with the square of the step) that keeps
    /// every end plastic now within Φ ≤ 1 + DRIFT; 1 if `df` already does.
    fn drift_fraction(&self, df: &[f64; 12]) -> f64 {
        let mut fraction: f64 = 1.0;
        for e in 0..2 {
            if self.on_surface(e) {
                let ((fx, my, mz), (dx, dy, dz)) = (end(&self.f, e), end(df, e));
                let (before, after) = (self.cap.phi(fx, my, mz), self.cap.phi(fx + dx, my + dy, mz + dz));
                if after > 1.0 + DRIFT {
                    let room = (1.0 + DRIFT - before).max(0.0);
                    fraction = fraction.min(0.9 * (room / (after - before).max(f64::MIN_POSITIVE)).sqrt());
                }
            }
        }
        fraction
    }

    /// `_load_step_ratio` for this piece: the smallest fraction of `df` that takes an elastic end
    /// onto the yield surface (1 if none crosses).
    fn yield_fraction(&self, df: &[f64; 12]) -> f64 {
        let mut tau: f64 = 1.0;
        for e in 0..2 {
            let ((fx, my, mz), (dx, dy, dz)) = (end(&self.f, e), end(df, e));
            let phi = |s: f64| self.cap.phi(fx + s * dx, my + s * dy, mz + s * dz);
            if phi(0.0) < 1.0 - ON_SURFACE && phi(1.0) > 1.0 {
                let (mut lo, mut hi) = (0.0, 1.0);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if mid <= lo || mid >= hi {
                        break;
                    }
                    if phi(mid) >= 1.0 { hi = mid } else { lo = mid }
                }
                tau = tau.min(hi);
            }
        }
        tau
    }
}

fn matvec(k: &Mat12, v: &[f64; 12]) -> [f64; 12] {
    let mut out = [0.0; 12];
    for r in 0..12 {
        out[r] = (0..12).map(|c| k[r][c] * v[c]).sum();
    }
    out
}

/// The pseudo-inverse of a symmetric 2×2 (numpy's `pinv`: singular values below 1e-15 of the
/// largest count as zero).
fn pinv2(s: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let (a, b, c) = (s[0][0], 0.5 * (s[0][1] + s[1][0]), s[1][1]);
    if b == 0.0 {
        // Diagonal (one end plastic, or uncoupled ends): exact, with no rounding from the rotation.
        let big = a.abs().max(c.abs());
        let inv = |x: f64| if big > 0.0 && x.abs() > 1e-15 * big { 1.0 / x } else { 0.0 };
        return [[inv(a), 0.0], [0.0, inv(c)]];
    }
    let (m, r) = ((a + c) / 2.0, ((a - c) / 2.0).hypot(b));
    let l = [m + r, m - r];
    let big = l[0].abs().max(l[1].abs());
    let theta = 0.5 * (2.0 * b).atan2(a - c);
    let (cs, sn) = (theta.cos(), theta.sin());
    let v = [[cs, sn], [-sn, cs]];
    let mut out = [[0.0; 2]; 2];
    for k in 0..2 {
        if big > 0.0 && l[k].abs() > 1e-15 * big {
            for i in 0..2 {
                for j in 0..2 {
                    out[i][j] += v[k][i] * v[k][j] / l[k];
                }
            }
        }
    }
    out
}

/// H = k G (12×2) and (Gᵀ k G)⁺.
fn plastic_terms(k: &Mat12, g: &[[f64; 12]; 2]) -> ([[f64; 12]; 2], [[f64; 2]; 2]) {
    let h = [matvec(k, &g[0]), matvec(k, &g[1])];
    let mut s = [[0.0; 2]; 2];
    for a in 0..2 {
        for b in 0..2 {
            s[a][b] = (0..12).map(|r| g[a][r] * h[b][r]).sum();
        }
    }
    (h, pinv2(s))
}

/// `Member3D.km` added to `k`: k − k G (Gᵀ k G)⁺ Gᵀ k.
fn with_km(k: &Mat12, g: &[[f64; 12]; 2]) -> Mat12 {
    let (h, s) = plastic_terms(k, g);
    let mut out = *k;
    for r in 0..12 {
        for c in 0..12 {
            let mut x = 0.0;
            for a in 0..2 {
                for b in 0..2 {
                    x += h[a][r] * s[a][b] * h[b][c];
                }
            }
            out[r][c] -= x;
        }
    }
    out
}

/// `Member3D.lamb`: the plastic deformation of each end, (Gᵀ k G)⁺ Gᵀ k Δd; negative = unloading.
fn lambda(k: &Mat12, g: &[[f64; 12]; 2], dd: &[f64; 12]) -> [f64; 2] {
    let (h, s) = plastic_terms(k, g);
    let hd = [0, 1].map(|a| (0..12).map(|r| h[a][r] * dd[r]).sum::<f64>());
    [s[0][0] * hd[0] + s[0][1] * hd[1], s[1][0] * hd[0] + s[1][1] * hd[1]]
}

/// Every member piece, with its forces after the primary loads (`r0`).
fn pieces(model: &Model, asm: &Assembly, push: &Combo, r0: &ComboResults, name: &str) -> Result<Vec<Piece>, StructError> {
    let mut out = Vec::new();
    let mut count: BTreeMap<&str, usize> = BTreeMap::new();
    for (i, p) in asm.parts.iter().enumerate() {
        let (Kind::Sub { member, x0 }, Some(mf)) = (&p.kind, p.el.member()) else { continue };
        let Some(m) = model.members.get(member) else { return invalid(format!("member {member} does not exist")) };
        let (Some(mat), Some(sec)) = (model.materials.get(&m.material), model.sections.get(&m.section)) else {
            return invalid(format!("member {member} names a material or section that does not exist"));
        };
        let (Some(fy), Some(zy), Some(zz)) = (mat.fy, sec.zy, sec.zz) else {
            return invalid(format!("member {member} needs fy on its material and zy, zz on its section for pushover"));
        };
        let k = count.entry(member.as_str()).or_insert(0);
        let f = r0.segment_end_forces.get(member).and_then(|s| s.get(*k)).map(|(_, f)| *f).unwrap_or([0.0; 12]);
        *k += 1;
        let &[a, b] = p.el.nodes() else { continue };
        let len = mf.geom.len;
        let mut piece = Piece {
            part: i,
            member: member.clone(),
            x0: *x0,
            nodes: [a, b],
            geom: mf.geom.clone(),
            offsets: [mf.offset_i, mf.offset_j],
            ke: local_k(mat.e, mat.g, sec, len, &mf.releases),
            kg1: local_kg(1.0, sec, len, &mf.releases),
            cap: Capacity { py: fy * sec.a, mpy: fy * zy, mpz: fy * zz },
            fer_push: member_fer(&mf.loads, &mf.geom, &mf.releases, push)?,
            f,
            reversed: [false; 2],
            plastic: [false; 2],
        };
        for e in 0..2 {
            let (fx, my, mz) = end(&piece.f, e);
            if piece.cap.phi(fx, my, mz) > 1.0 + ON_SURFACE {
                return Err(StructError::Pushover {
                    combo: name.to_string(),
                    what: format!("the primary loads alone pass the yield surface of member {member}"),
                });
            }
            piece.plastic[e] = piece.on_surface(e);
        }
        out.push(piece);
    }
    Ok(out)
}

/// What one trial step needs to know.
struct Push<'a> {
    asm: &'a Assembly,
    loads: &'a Loads,
    /// Piece index per part.
    by_part: Vec<Option<usize>>,
    s: &'a PushoverSettings,
    name: &'a str,
}

impl Push<'_> {
    /// `_pushover_step`: applies `frac` of the whole push, cut back so a hinge forms at its end.
    /// `Some(r)`: `r × frac` was applied; `None`: the stiffness is singular (a mechanism).
    fn step(
        &self,
        pieces: &mut [Piece],
        d: &mut [f64],
        frac: f64,
        step: usize,
        trials: &mut u32,
        flex0: &mut f64,
    ) -> Result<Option<f64>, StructError> {
        let asm = self.asm;
        let mut ratio = 1.0;
        for _ in 0..self.s.max_retries {
            *trials = trials.saturating_add(1);
            let kegs: Vec<Mat12> = pieces.iter().map(|p| p.keg(self.s.p_delta)).collect();
            let gs: Vec<[[f64; 12]; 2]> = pieces.iter().map(Piece::gradients).collect();
            let kts: Vec<Mat12> = pieces
                .iter()
                .zip(kegs.iter().zip(&gs))
                .map(|(p, (k, g))| {
                    let mut g = *g;
                    for e in 0..2 {
                        if p.reversed[e] {
                            g[e] = [0.0; 12];
                        }
                    }
                    with_km(k, &g)
                })
                .collect();
            let sky = asm.skyline(
                &Slack::default(),
                |i, part| match self.by_part.get(i).copied().flatten().and_then(|k| pieces.get(k).zip(kts.get(k))) {
                    Some((p, kt)) => to_nodes(&p.geom, kt, p.offsets[0], p.offsets[1]).iter().flatten().copied().collect(),
                    None => part.el.k_global(),
                },
                |g| at(&asm.spring_k, g),
            )?;
            let factor = sky.factor();
            if factor.non_finite {
                return invalid(format!("combination {} gave non-finite results; are the loads or stiffnesses out of range?", self.name));
            }
            if factor.zero_pivot_count > 0 {
                return Ok(None);
            }
            let scale = ratio * frac;
            let rhs: Vec<f64> = asm.unknowns.iter().map(|&g| scale * (at(&self.loads.p, g) - at(&self.loads.fer, g))).collect();
            let mut dd = vec![0.0; d.len()];
            for (&g, x) in asm.unknowns.iter().zip(factor.solve(&rhs)) {
                if let Some(y) = dd.get_mut(g) {
                    *y = x;
                }
            }
            // Displacement per unit push; the first step's is the elastic reference.
            let flex = dd.iter().fold(0.0_f64, |a, x| a.max(x.abs())) / scale.max(f64::MIN_POSITIVE);
            if *flex0 == 0.0 {
                *flex0 = flex;
            } else if flex > FLEX_LIMIT * *flex0 {
                return Ok(None);
            }
            let mut rerun = false;
            let mut tau: f64 = 1.0;
            let mut drift: f64 = 1.0;
            let mut dfs = Vec::with_capacity(pieces.len());
            for (k, p) in pieces.iter_mut().enumerate() {
                let (Some(keg), Some(g), Some(kt)) = (kegs.get(k), gs.get(k), kts.get(k)) else { continue };
                let ddl = p.local_disp(asm, &dd);
                let lam = lambda(keg, g, &ddl);
                for e in 0..2 {
                    // Only a plastic end can unload (an elastic end's column of G is zero).
                    let unloading = p.on_surface(e) && lam[e] < 0.0;
                    if unloading != p.reversed[e] {
                        p.reversed[e] = unloading;
                        rerun = true;
                    }
                }
                let mut df = matvec(kt, &ddl);
                for (x, f) in df.iter_mut().zip(&p.fer_push) {
                    *x += scale * f;
                }
                tau = tau.min(p.yield_fraction(&df));
                drift = drift.min(p.drift_fraction(&df));
                dfs.push(df);
            }
            if tau < TAU_ACCEPT {
                ratio *= tau;
                rerun = true;
            } else if drift < 1.0 {
                ratio *= drift;
                if ratio < MIN_RATIO {
                    return Ok(None);
                }
                rerun = true;
            }
            if !rerun {
                for (x, y) in d.iter_mut().zip(&dd) {
                    *x += y;
                }
                for (p, df) in pieces.iter_mut().zip(&dfs) {
                    for (x, y) in p.f.iter_mut().zip(df) {
                        *x += y;
                    }
                }
                return Ok(Some(ratio));
            }
        }
        Err(StructError::Pushover {
            combo: self.name.to_string(),
            what: format!("load step {step} did not settle after {} retries (hinges forming or unloading)", self.s.max_retries),
        })
    }
}

/// The primary factors plus `lf` × the push factors.
fn total_combo(combo: &Combo, push: &Combo, lf: f64) -> Combo {
    let mut c = combo.clone();
    for (case, f) in &push.factors {
        *c.factors.entry(case.clone()).or_insert(0.0) += lf * f;
    }
    c
}

/// One primary combination: preload, then push. Returns the final state, the push and the total
/// combination of the final state.
fn run_one(
    model: &Model,
    lin: &Linear,
    name: &str,
    combo: &Combo,
    push: &Combo,
    s: &PushoverSettings,
) -> Result<(ComboResults, PushCurve, Combo), StructError> {
    let asm = lin.asm;
    let pre = Settings { p_delta: s.p_delta, ..Settings::default() };
    let r0 = solve_one(model, lin, name, combo, &pre, false)?;
    let mut d = vec![0.0; asm.known.len()];
    for (node, disp) in &r0.displacements {
        let Some(&n) = asm.map.node_index.get(node) else { continue };
        for (k, v) in disp.iter().enumerate() {
            if let Some(x) = d.get_mut(asm.map.dof(n, k)) {
                *x = *v;
            }
        }
    }
    let mut pieces = pieces(model, asm, push, &r0, name)?;
    let mut by_part = vec![None; asm.parts.len()];
    for (k, p) in pieces.iter().enumerate() {
        if let Some(slot) = by_part.get_mut(p.part) {
            *slot = Some(k);
        }
    }
    let loads = combo_loads(model, asm, push)?;
    let ctx = Push { asm, loads: &loads, by_part, s, name };
    let control = |d: &[f64]| s.control.as_ref().map(|c| asm.map.node_index.get(&c.node).map_or(0.0, |&n| at(d, asm.map.dof(n, c.dof))));
    let inc = 1.0 / s.steps as f64;
    let mut curve = PushCurve {
        status: PushStatus::Completed,
        load_factor: 0.0,
        points: vec![PushPoint { load_factor: 0.0, control: control(&d) }],
        hinges: Vec::new(),
    };
    let mut trials = 1;
    let mut flex0 = 0.0;
    // Each partial step forms a hinge; a hinge that unloads can form again.
    let partial_cap = 4 * pieces.len() + s.max_retries as usize;
    'steps: for step in 1..=s.steps {
        let mut done = 0.0;
        let mut partial = 0;
        while done < FULL_STEP {
            partial += 1;
            if partial > partial_cap {
                return Err(StructError::Pushover {
                    combo: name.to_string(),
                    what: format!("load step {step} needed more than {partial_cap} partial steps"),
                });
            }
            let Some(r) = ctx.step(&mut pieces, &mut d, (1.0 - done) * inc, step, &mut trials, &mut flex0)? else {
                curve.status = PushStatus::Mechanism;
                curve.points.push(PushPoint { load_factor: curve.load_factor, control: control(&d) });
                break 'steps;
            };
            done += (1.0 - done) * r;
            curve.load_factor = (step as f64 - 1.0 + done) * inc;
            for p in &mut pieces {
                for e in 0..2 {
                    let now = p.on_surface(e);
                    if now && !p.plastic[e] {
                        let x = p.x0 + if e == 0 { 0.0 } else { p.geom.len };
                        let seen = curve.hinges.iter().any(|h| h.member == p.member && (h.x - x).abs() <= 1e-9 * (1.0 + x.abs()));
                        if !seen {
                            curve.hinges.push(Hinge { member: p.member.clone(), x, step, load_factor: curve.load_factor });
                        }
                    }
                    p.plastic[e] = now;
                }
            }
        }
        curve.load_factor = step as f64 * inc;
        let c = control(&d);
        curve.points.push(PushPoint { load_factor: curve.load_factor, control: c });
        if let (Some(c), Some(ctl)) = (c, &s.control)
            && c.abs() >= ctl.limit.abs()
        {
            curve.status = PushStatus::ControlLimit;
            break;
        }
    }

    let total = total_combo(combo, push, curve.load_factor);
    let total_loads = combo_loads(model, asm, &total)?;
    let forces: Vec<Vec<f64>> = asm
        .parts
        .iter()
        .enumerate()
        .map(|(i, part)| match ctx.by_part.get(i).copied().flatten().and_then(|k| pieces.get(k)) {
            Some(p) => p.node_forces(),
            None => {
                // Springs and shells stay elastic: K d + FER.
                let (gs, k) = (part.dofs(&asm.map), part.el.k_global());
                let w = gs.len();
                let fer = total_loads.fers.get(i);
                (0..w)
                    .map(|r| {
                        gs.iter().enumerate().map(|(c, &g)| k.get(r * w + c).copied().unwrap_or(0.0) * at(&d, g)).sum::<f64>()
                            + fer.and_then(|f| f.get(r)).copied().unwrap_or(0.0)
                    })
                    .collect()
            }
        })
        .collect();
    let mut r = collect(asm, &total_loads, &d, &forces, &Slack::default());
    r.p_delta = s.p_delta;
    r.iterations = trials;
    Ok((r, curve, total))
}

/// Pushes `settings.push_combo` onto every primary combination. `Err` only for an invalid or too
/// large model or settings; a combination that fails is a `ComboOutcome::Failed` in the results.
pub fn pushover(model: &Model, settings: &PushoverSettings) -> Result<Pushover, StructError> {
    settings.validate()?;
    // A primary combination may be empty: the push then starts from the unloaded structure.
    model.validate_with(true)?;
    if let Some((n, _)) = model.members.iter().find(|(_, m)| m.kind != Behaviour::Both) {
        return invalid(format!("not supported yet: pushover with tension- or compression-only members (member {n})"));
    }
    if let Some((n, _)) = model.springs.iter().find(|(_, s)| s.kind != Behaviour::Both) {
        return invalid(format!("not supported yet: pushover with tension- or compression-only springs (spring {n})"));
    }
    if let Some(s) = model.support_springs.iter().find(|s| s.direction != SpringDirection::Both) {
        return invalid(format!("not supported yet: pushover with one-way support springs (at node {})", s.node));
    }
    for (n, m) in &model.members {
        let fy = model.materials.get(&m.material).and_then(|x| x.fy);
        let sec = model.sections.get(&m.section);
        if !fy.is_some_and(|f| f > 0.0) || sec.and_then(|s| s.zy).is_none() || sec.and_then(|s| s.zz).is_none() {
            return invalid(format!("member {n} needs fy (above zero) on its material and zy, zz on its section for pushover"));
        }
    }
    if let Some(c) = &settings.control
        && !model.nodes.contains_key(&c.node)
    {
        return invalid(format!("control node {} does not exist", c.node));
    }
    let Some(push) = model.combos.get(&settings.push_combo) else {
        return invalid(format!("push_combo {} is not a load combination of the model", settings.push_combo));
    };
    if push.factors.is_empty() {
        return invalid(format!("push_combo {} has no load cases", settings.push_combo));
    }
    let primaries: BTreeMap<&String, &Combo> = model
        .combos
        .iter()
        .filter(|(n, _)| **n != settings.push_combo)
        .filter(|(_, c)| settings.combo_tags.as_ref().is_none_or(|tags| c.tags.iter().any(|t| tags.contains(t))))
        .collect();
    if primaries.is_empty() {
        return invalid("no primary load combination to push from (add one, even with no loads)".into());
    }

    let (asm, work, held) = prepare(model, settings.hold_loose_rotations)?;
    let solved = work.as_ref().unwrap_or(model);
    let lin = Linear { asm: &asm, factor: asm.factor()? };
    let motions = lin.unstable().then(|| lin.free_motions(solved));
    let cases = load_cases(model);
    let used = |c: &String| push.factors.contains_key(c) || primaries.values().any(|k| k.factors.contains_key(c));
    let unused_cases = cases.iter().filter(|c| !used(c)).map(|c| c.to_string()).collect();
    let mut view_model = model.clone();
    let mut out = BTreeMap::new();
    let mut curves = BTreeMap::new();
    for (name, combo) in primaries {
        let outcome = match &motions {
            Some(motions) => ComboOutcome::Failed(StructError::Unstable { motions: motions.clone() }),
            None => match run_one(solved, &lin, name, combo, push, settings) {
                Ok((r, _, _)) if !all_finite(&r) => ComboOutcome::Failed(StructError::Invalid {
                    what: format!("combination {name} gave non-finite results; are the loads or stiffnesses out of range?"),
                }),
                Ok((r, curve, total)) => match release_holds(r, &held, model) {
                    Ok(mut r) => {
                        r.missing_cases = total.factors.keys().filter(|c| !cases.contains(c)).cloned().collect();
                        view_model.combos.insert(name.clone(), total);
                        curves.insert(name.clone(), curve);
                        ComboOutcome::Solved(r)
                    }
                    Err(n) => ComboOutcome::Failed(StructError::Invalid { what: format!("a held loose rotation at {n} carries load") }),
                },
                Err(e) => ComboOutcome::Failed(e),
            },
        };
        out.insert(name.clone(), outcome);
    }
    Ok(Pushover { results: Results::new(out, unused_cases, view_model), curves })
}

#[cfg(test)]
mod tests {
    use super::*;

    const CAP: Capacity = Capacity { py: 1000.0, mpy: 50.0, mpz: 200.0 };

    #[test]
    fn the_gradient_matches_finite_differences_with_signs() {
        for (fx, my, mz) in [(300.0, -20.0, 150.0), (-450.0, 10.0, -90.0), (0.0, 0.0, -200.0)] {
            let g = CAP.grad(fx, my, mz);
            let h = 1e-4;
            let fd = [
                (CAP.phi(fx + h, my, mz) - CAP.phi(fx - h, my, mz)) / (2.0 * h),
                (CAP.phi(fx, my + h, mz) - CAP.phi(fx, my - h, mz)) / (2.0 * h),
                (CAP.phi(fx, my, mz + h) - CAP.phi(fx, my, mz - h)) / (2.0 * h),
            ];
            for k in 0..3 {
                assert!((g[k] - fd[k]).abs() <= 1e-6 * (1.0 + fd[k].abs()), "{k}: {} vs {}", g[k], fd[k]);
            }
        }
    }

    /// test_pushover.py::test_load_step_ratio_detects_yield_overshoot, with the force path signed.
    #[test]
    fn the_step_fraction_lands_on_the_surface() {
        let p = Piece {
            part: 0,
            member: "M".into(),
            x0: 0.0,
            nodes: [0, 1],
            geom: MemberGeom { len: 1.0, t: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] },
            offsets: [[0.0; 3]; 2],
            ke: [[0.0; 12]; 12],
            kg1: [[0.0; 12]; 12],
            cap: CAP,
            fer_push: [0.0; 12],
            f: {
                let mut f = [0.0; 12];
                f[0] = 500.0;
                f
            },
            reversed: [false; 2],
            plastic: [false; 2],
        };
        let mut df = [0.0; 12];
        df[0] = 750.0;
        // PyNite's test: 0.60 < τ < 0.75; exactly (1000 − 500)/750.
        assert!((p.yield_fraction(&df) - 2.0 / 3.0).abs() < 1e-12);
        // Unloading towards the other side crosses at -1000: (1000 + 500)/2250.
        df[0] = -2250.0;
        assert!((p.yield_fraction(&df) - 1500.0 / 2250.0).abs() < 1e-12);
        df[0] = -400.0;
        assert_eq!(p.yield_fraction(&df), 1.0);
    }

    #[test]
    fn pinv2_drops_a_zero_column() {
        let p = pinv2([[4.0, 0.0], [0.0, 0.0]]);
        assert_eq!(p, [[0.25, 0.0], [0.0, 0.0]]);
        let q = pinv2([[2.0, 1.0], [1.0, 3.0]]);
        let inv = [[0.6, -0.2], [-0.2, 0.4]];
        for i in 0..2 {
            for j in 0..2 {
                assert!((q[i][j] - inv[i][j]).abs() < 1e-14);
            }
        }
    }
}
