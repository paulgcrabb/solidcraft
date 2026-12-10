//! Modal analysis: natural frequencies and mode shapes, adapted from PyNite `FEModel3D.py`
//! (`analyze_modal`, `M`), `Member3D.py` (`m`, `_m_unc`, `consistent_m`, `lumped_m`,
//! `_calc_load_mass`) and `Node3D.py` (`M`, `_calc_mass`); MIT, see the notice in `lib.rs`.
//!
//! New code: subspace iteration (`eigen`) instead of SciPy's `eigsh`, a Sturm-sequence check that no
//! mode below the highest one reported was skipped, the polar radius of gyration for the torsional
//! mass, and mode shapes with a fixed sign.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::analysis::Linear;
use crate::assemble::{Assembly, Kind, Slack, assemble};
use crate::eigen::lowest;
use crate::error::StructError;
use crate::fer::{MemberLoads, member_user_loads};
use crate::member::{consistent_m, local_m, lumped_m, to_nodes};
use crate::model::*;
use crate::stability::hold_loose_rotations;

/// Most modes one analysis may ask for.
pub const MAX_MODES: usize = 200;

/// What [`modes`] needs besides the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModalSettings {
    /// Modes to find, 1..=[`MAX_MODES`], the lowest first.
    pub modes: usize,
    /// The combination whose loads become mass (PyNite's `mass_combo_name`). Self-weight in it gives
    /// each member its consistent mass; node and member loads in `mass_direction` give lumped mass
    /// (m = |F| / `gravity`). With no combinations in the model, "Combo 1" = 1.0 × "Case 1".
    pub mass_combo: String,
    /// The global direction whose loads count as mass.
    pub mass_direction: GlobalDir,
    /// Acceleration due to gravity in the model's units (9806.65 for N and mm: mass in tonnes).
    pub gravity: f64,
    pub hold_loose_rotations: bool,
}

/// The modes found, lowest frequency first.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Modes {
    /// Natural frequencies, cycles per second when K and M are in consistent units.
    pub frequencies: Vec<f64>,
    /// Per mode, per node: global DX DY DZ RX RY RZ, scaled so φᵀMφ = 1, signed so the largest
    /// translation (the largest component, if nothing translates) is positive.
    pub shapes: Vec<BTreeMap<String, [f64; 6]>>,
    /// Subspace iteration passes.
    pub iterations: u32,
}

fn invalid<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

impl ModalSettings {
    pub fn validate(&self) -> Result<(), StructError> {
        if !(1..=MAX_MODES).contains(&self.modes) {
            return invalid(format!("modes must be 1 to {MAX_MODES}"));
        }
        if !(self.gravity.is_finite() && self.gravity > 0.0) {
            return invalid("gravity must be a finite number above zero".into());
        }
        Ok(())
    }
}

/// `_calc_load_mass`: the member piece's load mass (|ΣF| / g along `dir`) and where it acts.
fn load_mass(loads: &MemberLoads, t: &[[f64; 3]; 3], combo: &Combo, dir: [f64; 3], g: f64, len: f64) -> (f64, f64) {
    // A local or global force vector's component along `dir`; moments carry no mass.
    let along = |d: LoadDir, p: f64| -> f64 {
        let v = match d {
            LoadDir::Fx | LoadDir::Fy | LoadDir::Fz => {
                let k = match d {
                    LoadDir::Fx => 0,
                    LoadDir::Fy => 1,
                    _ => 2,
                };
                t.get(k).map_or([0.0; 3], |r| [r[0] * p, r[1] * p, r[2] * p])
            }
            LoadDir::FX => [p, 0.0, 0.0],
            LoadDir::FY => [0.0, p, 0.0],
            LoadDir::FZ => [0.0, 0.0, p],
            _ => [0.0; 3],
        };
        v[0] * dir[0] + v[1] * dir[1] + v[2] * dir[2]
    };
    let (mut sum, mut sum_x) = (0.0, 0.0);
    for (case, &factor) in &combo.factors {
        for l in loads.point.iter().filter(|l| &l.case == case) {
            let c = along(l.dir, l.p);
            sum += factor * c;
            sum_x += factor * c * l.x;
        }
        for l in loads.dist.iter().filter(|l| &l.case == case) {
            let (x1, x2) = (l.x1.unwrap_or(0.0), l.x2.unwrap_or(len));
            let (c1, c2) = (along(l.dir, l.w1), along(l.dir, l.w2));
            sum += factor * (c1 + c2) / 2.0 * (x2 - x1);
            sum_x += factor * (x2 - x1) / 6.0 * ((2.0 * x1 + x2) * c1 + (x1 + 2.0 * x2) * c2);
        }
    }
    let x = if sum != 0.0 { sum_x / sum } else { len / 2.0 };
    ((sum / g).abs(), x)
}

/// Every part's global mass matrix ((6·nodes)², row-major) and the node masses per global DOF.
fn masses(model: &Model, asm: &Assembly, combo: &Combo, s: &ModalSettings) -> Result<(Vec<Vec<f64>>, Vec<f64>), StructError> {
    let dir = match s.mass_direction {
        GlobalDir::FX => [1.0, 0.0, 0.0],
        GlobalDir::FY => [0.0, 1.0, 0.0],
        GlobalDir::FZ => [0.0, 0.0, 1.0],
    };
    let mut user: BTreeMap<&str, MemberLoads> = BTreeMap::new();
    let mut parts = Vec::with_capacity(asm.parts.len());
    for p in &asm.parts {
        let w = 6 * p.el.nodes().len();
        let (Kind::Sub { member, x0 }, Some(mf)) = (&p.kind, p.el.member()) else {
            parts.push(vec![0.0; w * w]);
            continue;
        };
        let Some(m) = model.members.get(member) else { return invalid(format!("member {member} does not exist")) };
        let (Some(mat), Some(sec)) = (model.materials.get(&m.material), model.sections.get(&m.section)) else {
            return invalid(format!("member {member} names a material or section that does not exist"));
        };
        if !user.contains_key(member.as_str()) {
            user.insert(member.as_str(), member_user_loads(model, member)?);
        }
        let len = mf.geom.len;
        let loads = user.get(member.as_str()).map(|l| l.slice(*x0, x0 + len)).unwrap_or_default();
        let (lm, x) = load_mass(&loads, &mf.geom.t, combo, dir, s.gravity, len);
        // `consistent_m`: the combination factor of every self-weight entry in it (not the entry's
        // own factor or direction, as in PyNite) times the piece's weight over g.
        let material: f64 =
            model.self_weight.iter().filter_map(|sw| combo.factors.get(&sw.case)).map(|f| f * mat.weight_density * len * sec.a / s.gravity).sum();
        let local = local_m(&lumped_m(lm, x, len), &consistent_m(material, sec, len), &mf.releases);
        parts.push(to_nodes(&mf.geom, &local, mf.offset_i, mf.offset_j).iter().flatten().copied().collect());
    }
    let mut node = vec![0.0; asm.known.len()];
    let k = match s.mass_direction {
        GlobalDir::FX => 0,
        GlobalDir::FY => 1,
        GlobalDir::FZ => 2,
    };
    for (name, &n) in &asm.map.node_index {
        let total: f64 =
            model.node_loads.iter().filter(|l| &l.node == name && l.dof == k).filter_map(|l| combo.factors.get(&l.case).map(|f| f * l.p)).sum();
        let mass = (total / s.gravity).abs();
        if mass > 0.0 {
            for d in 0..3 {
                if let Some(x) = node.get_mut(asm.map.dof(n, d)) {
                    *x += mass;
                }
            }
        }
    }
    Ok((parts, node))
}

/// The component that fixes a mode's sign: the largest translation, or the largest rotation when
/// nothing really translates (every translation at most 1e-9 of the shape's largest component, the
/// round-off of a pure torsional mode, whose sign would otherwise be chance); among those within 1e-6
/// of it, the first in node-name order, then by degree of freedom, so mirror images in a symmetric
/// frame are settled the same way every time (`tools/pynite-oracle` does the same).
fn sign_lead(names: &[String], at: impl Fn(usize, usize) -> f64) -> f64 {
    let comps = |dofs: std::ops::Range<usize>| (0..names.len()).flat_map(move |i| dofs.clone().map(move |k| (i, k)));
    let big = |dofs: std::ops::Range<usize>| comps(dofs).map(|(i, k)| at(i, k).abs()).fold(0.0_f64, f64::max);
    let dofs = if big(0..3) > 1e-9 * big(0..6) { 0..3 } else { 3..6 };
    let top = big(dofs.clone());
    comps(dofs).map(|(i, k)| at(i, k)).find(|x| top > 0.0 && x.abs() >= top * (1.0 - 1e-6)).unwrap_or(0.0)
}

/// Finds the lowest `settings.modes` natural frequencies and mode shapes. Tension/compression-only
/// members and one-way springs count as active, as in PyNite; quads, plates and springs add stiffness
/// but no mass. `Err` for an invalid, unstable or massless model, or when the iteration fails.
pub fn modes(model: &Model, settings: &ModalSettings) -> Result<Modes, StructError> {
    settings.validate()?;
    model.validate()?;
    let combo = match (model.combos.get(&settings.mass_combo), model.combos.is_empty() && settings.mass_combo == "Combo 1") {
        (Some(c), _) => c.clone(),
        (None, true) => Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), 1.0)]), tags: vec![] },
        (None, false) => {
            let have: Vec<&str> = model.combos.keys().map(String::as_str).collect();
            return invalid(format!("mass_combo `{}` is not a combination of the model (it has: {})", settings.mass_combo, have.join(", ")));
        }
    };
    if !settings.hold_loose_rotations
        && let Some(name) = model.members.iter().find(|(_, m)| m.releases[3] && m.releases[9]).map(|(n, _)| n)
    {
        return invalid(format!("member {name} has its twist released at both ends"));
    }
    let mut asm = assemble(model)?;
    let work = settings.hold_loose_rotations.then(|| hold_loose_rotations(model, &asm)).flatten().map(|(w, _)| w);
    if let Some(w) = &work {
        asm = assemble(w)?;
    }
    let solved = work.as_ref().unwrap_or(model);
    let lin = Linear { asm: &asm, factor: asm.factor()? };
    if lin.unstable() {
        return Err(StructError::Unstable { motions: lin.free_motions(solved) });
    }
    let (part_m, node_m) = masses(solved, &asm, &combo, settings)?;

    // `FEModel3D.M`: the diagonal over every DOF, then a tiny mass (1e-6 of the smallest one) on each
    // DOF that has none, so M is positive definite.
    let mut diag = node_m.clone();
    for (p, m) in asm.parts.iter().zip(&part_m) {
        let gs = p.dofs(&asm.map);
        let w = gs.len();
        for (r, &g) in gs.iter().enumerate() {
            if let Some(x) = diag.get_mut(g) {
                *x += m.get(r * w + r).copied().unwrap_or(0.0);
            }
        }
    }
    let Some(smallest) = diag.iter().copied().filter(|x| *x > 0.0).reduce(f64::min) else {
        return invalid("the model is massless: the mass combination has no self-weight and no load in the mass direction".into());
    };
    let eps = smallest * 1e-6;
    let extra: Vec<f64> = node_m.iter().zip(&diag).map(|(n, d)| if *d == 0.0 { n + eps } else { *n }).collect();

    let n = asm.unknowns.len();
    if settings.modes > n {
        return invalid(format!("modes ({}) is more than the structure's {n} free degrees of freedom", settings.modes));
    }
    let mut slot = vec![usize::MAX; asm.known.len()];
    for (u, &g) in asm.unknowns.iter().enumerate() {
        if let Some(s) = slot.get_mut(g) {
            *s = u;
        }
    }
    let part_slots: Vec<Vec<usize>> =
        asm.parts.iter().map(|p| p.dofs(&asm.map).iter().map(|&g| slot.get(g).copied().unwrap_or(usize::MAX)).collect()).collect();
    let m_mul = |x: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0; n];
        for (ss, m) in part_slots.iter().zip(&part_m) {
            let w = ss.len();
            for (r, &sr) in ss.iter().enumerate() {
                let add: f64 = ss.iter().enumerate().filter_map(|(c, &sc)| x.get(sc).map(|xc| m.get(r * w + c).copied().unwrap_or(0.0) * xc)).sum();
                if let Some(v) = y.get_mut(sr) {
                    *v += add;
                }
            }
        }
        for (u, &g) in asm.unknowns.iter().enumerate() {
            if let (Some(v), Some(xu)) = (y.get_mut(u), x.get(u)) {
                *v += extra.get(g).copied().unwrap_or(0.0) * xu;
            }
        }
        y
    };
    let m_diag: Vec<f64> = asm.unknowns.iter().map(|&g| diag.get(g).copied().map_or(0.0, |d| if d == 0.0 { eps } else { d })).collect();
    let mut k_all = asm.spring_k.clone();
    for p in &asm.parts {
        let (gs, k) = (p.dofs(&asm.map), p.el.k_global());
        let w = gs.len();
        for (r, &g) in gs.iter().enumerate() {
            if let Some(x) = k_all.get_mut(g) {
                *x += k.get(r * w + r).copied().unwrap_or(0.0);
            }
        }
    }
    let k_diag: Vec<f64> = asm.unknowns.iter().map(|&g| k_all.get(g).copied().unwrap_or(0.0)).collect();
    let eig = lowest(n, settings.modes, &k_diag, &m_diag, |b| lin.factor.solve(b), m_mul).map_err(|what| StructError::Modal { what })?;

    // Sturm sequence: K - σM, σ just above the highest mode reported, has as many negative pivots as
    // eigenvalues below σ. Ritz values are upper bounds, so more pivots than Ritz values below σ
    // means a mode was skipped.
    let top = eig.values.get(settings.modes.saturating_sub(1)).copied().unwrap_or(0.0);
    let sigma = top * (1.0 + 1e-6);
    let expected = eig.values.iter().filter(|v| **v < sigma).count();
    let shifted = asm.skyline(
        &Slack::default(),
        |i, p| {
            let mut k = p.el.k_global();
            if let Some(m) = part_m.get(i) {
                for (a, b) in k.iter_mut().zip(m) {
                    *a -= sigma * b;
                }
            }
            k
        },
        |g| asm.spring_k.get(g).copied().unwrap_or(0.0) - sigma * extra.get(g).copied().unwrap_or(0.0),
    )?;
    let below = shifted.negative_pivots();
    if below > expected {
        return Err(StructError::Modal {
            what: format!(
                "{below} modes lie below {:.6} Hz but the iteration found {expected}; a mode was skipped",
                sigma.sqrt() / (2.0 * std::f64::consts::PI)
            ),
        });
    }

    let mut frequencies = Vec::with_capacity(settings.modes);
    let mut shapes = Vec::with_capacity(settings.modes);
    for (value, vector) in eig.values.iter().zip(&eig.vectors).take(settings.modes) {
        // Supported and enforced DOFs do not move in a mode.
        let mut full = vec![0.0; asm.known.len()];
        for (&g, x) in asm.unknowns.iter().zip(vector) {
            if let Some(y) = full.get_mut(g) {
                *y = *x;
            }
        }
        let lead = sign_lead(&asm.map.node_names, |i, k| full.get(asm.map.dof(i, k)).copied().unwrap_or(0.0));
        let sign = if lead < 0.0 { -1.0 } else { 1.0 };
        let mut shape = BTreeMap::new();
        for (i, name) in asm.map.node_names.iter().enumerate() {
            let mut d = [0.0; 6];
            for (k, x) in d.iter_mut().enumerate() {
                *x = sign * full.get(asm.map.dof(i, k)).copied().unwrap_or(0.0);
            }
            shape.insert(name.clone(), d);
        }
        frequencies.push(value.max(0.0).sqrt() / (2.0 * std::f64::consts::PI));
        shapes.push(shape);
    }
    Ok(Modes { frequencies, shapes, iterations: eig.iterations })
}
