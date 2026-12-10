//! Linear, tension/compression-only and P-Delta analysis, adapted from PyNite `FEModel3D.py`
//! (`analyze_linear`, `analyze`, `analyze_PDelta`, `Kg`) and `Analysis.py` (`_prepare_model`,
//! `_identify_combos`, `_first_order`, `_PDelta`, `_check_TC_convergence`, `_calc_reactions`,
//! `_check_statics`); MIT, see the notice in `lib.rs`.
//!
//! New code: one outcome per combination, the statics check as a number (`Statics`), named free
//! motions and loose-rotation holds (`stability`), and the iteration state kept per combination
//! (`Slack`) instead of on the elements.

use std::collections::{BTreeMap, BTreeSet};

use crate::assemble::{Assembly, Kind, Slack, assemble};
use crate::error::{FreeMotion, StructError};
use crate::member::{cross, member_geom};
use crate::model::*;
use crate::results::*;
use crate::skyline::Factor;
use crate::stability::{hold_loose_rotations, name_motions};

/// Statics residual limit, relative (claude_fusion's balance limit).
const STATICS_LIMIT: f64 = 1e-6;

/// The factored stiffness of a model.
pub(crate) struct Linear<'a> {
    pub asm: &'a Assembly,
    pub factor: Factor,
}

impl Linear<'_> {
    pub(crate) fn unstable(&self) -> bool {
        self.factor.zero_pivot_count > 0 || self.factor.non_finite
    }

    /// The factor's zero pivots as named free motions (G5), plus "and N more" past the six recorded.
    pub(crate) fn free_motions(&self, model: &Model) -> Vec<FreeMotion> {
        let ndof = self.asm.known.len();
        // Null vectors live on the unknown DOFs; spread them over all DOFs (held ones stay 0).
        let vectors: Vec<Vec<f64>> = self
            .factor
            .zero_pivots
            .iter()
            .map(|&k| {
                let mut full = vec![0.0; ndof];
                for (&g, x) in self.asm.unknowns.iter().zip(self.factor.null_vector(k)) {
                    if let Some(y) = full.get_mut(g) {
                        *y = x;
                    }
                }
                full
            })
            .collect();
        let mut motions = name_motions(model, &self.asm.map, &vectors);
        let more = self.factor.zero_pivot_count.saturating_sub(self.factor.zero_pivots.len());
        if more > 0 {
            motions.push(FreeMotion { description: format!("and {more} more free motions"), nodes: vec![] });
        }
        motions
    }
}

/// The combinations to solve: all, or those tagged with any of `settings.combo_tags`
/// (`_identify_combos`). With none defined, PyNite's "Combo 1" = 1.0 × "Case 1".
pub(crate) fn select_combos(model: &Model, settings: &Settings) -> BTreeMap<String, Combo> {
    let all = if model.combos.is_empty() {
        BTreeMap::from([("Combo 1".to_string(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), 1.0)]), tags: vec![] })])
    } else {
        model.combos.clone()
    };
    match &settings.combo_tags {
        None => all,
        Some(tags) => all.into_iter().filter(|(_, c)| c.tags.iter().any(|t| tags.contains(t))).collect(),
    }
}

/// The load cases some load entry names.
pub(crate) fn load_cases(model: &Model) -> BTreeSet<&String> {
    model
        .node_loads
        .iter()
        .map(|l| &l.case)
        .chain(model.member_point_loads.iter().map(|l| &l.case))
        .chain(model.member_dist_loads.iter().map(|l| &l.case))
        .chain(model.self_weight.iter().map(|l| &l.case))
        .chain(model.pressures.iter().map(|l| &l.case))
        .collect()
}

/// Solves every selected combination. `Err` only for an invalid or too large model.
pub fn analyze(model: &Model, settings: &Settings) -> Result<Results, StructError> {
    settings.validate()?;
    model.validate()?;
    let (asm, work, held) = prepare(model, settings.hold_loose_rotations)?;
    let solved = work.as_ref().unwrap_or(model);
    let factor = asm.factor()?;
    let lin = Linear { asm: &asm, factor };
    let motions = lin.unstable().then(|| lin.free_motions(solved));
    let combos = select_combos(model, settings);
    if let (true, Some(tags)) = (combos.is_empty(), &settings.combo_tags) {
        return Err(StructError::Invalid { what: format!("combo_tags {tags:?} select no load combination") });
    }
    let nonlinear = is_nonlinear(solved);
    let cases = load_cases(model);
    let unused_cases = cases.iter().filter(|c| !combos.values().any(|k| k.factors.contains_key(**c))).map(|c| c.to_string()).collect();
    let mut out = BTreeMap::new();
    for (name, combo) in &combos {
        let outcome = match &motions {
            Some(motions) => ComboOutcome::Failed(StructError::Unstable { motions: motions.clone() }),
            None => match solve_one(solved, &lin, name, combo, settings, nonlinear) {
                // An overflowing load or factor: finite input, NaN/inf output.
                Ok(r) if !all_finite(&r) => ComboOutcome::Failed(StructError::Invalid {
                    what: format!("combination {name} gave non-finite results; are the loads or stiffnesses out of range?"),
                }),
                Ok(r) if settings.statics_is_error && !(r.statics.relative <= STATICS_LIMIT) => ComboOutcome::Failed(StructError::Statics {
                    combo: name.clone(),
                    relative: r.statics.relative,
                    shells: !model.quads.is_empty() || !model.plates.is_empty(),
                }),
                Ok(r) => match release_holds(r, &held, model) {
                    Ok(mut r) => {
                        r.missing_cases = combo.factors.keys().filter(|c| !cases.contains(c)).cloned().collect();
                        ComboOutcome::Solved(r)
                    }
                    Err(n) => ComboOutcome::Failed(StructError::Invalid { what: format!("a held loose rotation at {n} carries load") }),
                },
                Err(e) => ComboOutcome::Failed(e),
            },
        };
        out.insert(name.clone(), outcome);
    }
    Ok(Results::new(out, unused_cases, model.clone()))
}

/// The assembly to solve. With `hold`, loose rotations are held on a copy of the model, never the
/// caller's (G5a): the copy and the held nodes come back too. Without it, a member with its twist
/// released at both ends is refused.
pub(crate) fn prepare(model: &Model, hold: bool) -> Result<(Assembly, Option<Model>, Vec<String>), StructError> {
    if !hold && let Some(name) = model.members.iter().find(|(_, m)| m.releases[3] && m.releases[9]).map(|(n, _)| n) {
        return Err(StructError::Invalid { what: format!("member {name} has its twist released at both ends") });
    }
    let asm = assemble(model)?;
    match hold.then(|| hold_loose_rotations(model, &asm)).flatten() {
        Some((work, held)) => Ok((assemble(&work)?, Some(work), held)),
        None => Ok((asm, None, Vec::new())),
    }
}

/// Checks that the held loose rotations carry nothing (|reaction| ≤ 1e-9 × the largest reaction),
/// then drops them from the reactions: zeroed, or the whole entry when the caller's model doesn't
/// support the node. `Err(node)` for the first hold that carries load.
pub(crate) fn release_holds(mut r: ComboResults, held: &[String], model: &Model) -> Result<ComboResults, String> {
    let largest = r.reactions.values().flatten().fold(0.0_f64, |a, x| a.max(x.abs()));
    for n in held {
        let Some(rxn) = r.reactions.get_mut(n) else { continue };
        if rxn.iter().skip(3).any(|x| x.abs() > 1e-9 * largest) {
            return Err(n.clone());
        }
        rxn.iter_mut().skip(3).for_each(|x| *x = 0.0);
        let supported =
            model.supports.contains_key(n) || model.support_springs.iter().any(|s| &s.node == n) || model.enforced.iter().any(|e| &e.node == n);
        if !supported {
            r.reactions.remove(n);
        }
    }
    Ok(r)
}

pub(crate) fn all_finite(r: &ComboResults) -> bool {
    r.displacements.values().flatten().chain(r.reactions.values().flatten()).all(|x| x.is_finite())
        && r.segment_end_forces.values().flatten().all(|(x0, f)| x0.is_finite() && f.iter().all(|x| x.is_finite()))
        && r.member_end_forces.values().flatten().chain(r.spring_axial.values()).all(|x| x.is_finite())
        && r.statics.relative.is_finite()
}

fn add_at(v: &mut [f64], g: usize, x: f64) {
    if let Some(y) = v.get_mut(g) {
        *y += x;
    }
}

pub(crate) fn at(v: &[f64], g: usize) -> f64 {
    v.get(g).copied().unwrap_or(0.0)
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Rows of `t` applied to the three 3-DOF groups of a 12-vector (global to local).
pub(crate) fn to_local(t: &[[f64; 3]; 3], g: &[f64]) -> [f64; 12] {
    let mut l = [0.0; 12];
    for (r, x) in l.iter_mut().enumerate() {
        let b = r / 3 * 3;
        *x = (0..3).map(|c| t[r % 3][c] * at(g, b + c)).sum();
    }
    l
}

/// Whether any member, spring or support spring is tension/compression-only or one-way.
fn is_nonlinear(model: &Model) -> bool {
    model.members.values().any(|m| m.kind != Behaviour::Both)
        || model.springs.values().any(|s| s.kind != Behaviour::Both)
        || model.support_springs.iter().any(|s| s.direction != SpringDirection::Both)
}

/// One combination: a single solve of the shared factor, or, with tension/compression-only
/// elements or one-way springs, PyNite's iteration (`_first_order`): start with everything active,
/// solve, switch elements (`tc_update`), and refactor until nothing switches. With `p_delta`, each
/// iteration solves twice, as `_PDelta`: once with the elastic stiffness, then once more with every
/// active member piece's geometric stiffness for its axial force from the first solve.
pub(crate) fn solve_one(
    model: &Model,
    lin: &Linear,
    name: &str,
    combo: &Combo,
    settings: &Settings,
    nonlinear: bool,
) -> Result<ComboResults, StructError> {
    if !nonlinear && !settings.p_delta {
        return Ok(solve_combo(model, lin, combo, &Slack::default(), None)?.0);
    }
    let limit = if nonlinear { settings.max_iter.clamp(1, MAX_ITER) } else { 1 };
    let mut slack = Slack { support: vec![false; model.support_springs.len()], ..Slack::default() };
    let mut own: Option<Linear> = None;
    for it in 1..=limit {
        if it > 1 {
            // A state reached during iteration can be a mechanism (all bracing slack).
            let l = Linear { asm: lin.asm, factor: lin.asm.factor_with(&slack, None)? };
            if l.unstable() {
                return Err(StructError::Unstable { motions: l.free_motions(model) });
            }
            own = Some(l);
        }
        let (mut r, d) = solve_combo(model, own.as_ref().unwrap_or(lin), combo, &slack, None)?;
        if settings.p_delta {
            let axial = piece_axial(lin.asm, &slack, &d);
            // Not positive definite (a zero or negative pivot): the compression has reached a
            // buckling load, where PyNite would return numbers that mean nothing.
            let second = Linear { asm: lin.asm, factor: lin.asm.factor_with(&slack, Some(&axial))? };
            if second.factor.non_finite {
                return Err(StructError::Invalid {
                    what: format!("combination {name} gave non-finite results; are the loads or stiffnesses out of range?"),
                });
            }
            if second.unstable() {
                return Err(StructError::Buckled { combo: name.to_string() });
            }
            r = solve_combo(model, &second, combo, &slack, Some(&axial))?.0;
            r.p_delta = true;
        }
        if !nonlinear || !tc_update(model, lin.asm, name, &r, &mut slack, settings)? {
            r.iterations = it;
            return Ok(r);
        }
    }
    Err(StructError::NotConverged { combo: name.to_string(), iterations: limit })
}

/// `_check_TC_convergence`: switches one-way support springs, tension/compression-only springs and
/// members on or off from the solution `r`, all against the same solution. `true` if any switched.
fn tc_update(model: &Model, asm: &Assembly, name: &str, r: &ComboResults, slack: &mut Slack, settings: &Settings) -> Result<bool, StructError> {
    let (stol, mtol) = (settings.spring_tolerance, settings.member_tolerance);
    let mut changed = false;
    let disp = |n: &str| r.displacements.get(n).copied().unwrap_or([0.0; 6]);

    for (i, s) in model.support_springs.iter().enumerate() {
        let d = disp(&s.node).get(s.dof).copied().unwrap_or(0.0);
        let should_be_active = match s.direction {
            SpringDirection::Both => continue,
            SpringDirection::Minus => d <= -stol,
            SpringDirection::Plus => d >= stol,
        };
        if let Some(off) = slack.support.get_mut(i).filter(|off| **off == should_be_active) {
            *off = !should_be_active;
            changed = true;
        }
    }

    for p in &asm.parts {
        let Kind::Spring { name: sn, t } = &p.kind else { continue };
        let Some(s) = model.springs.get(sn).filter(|s| s.kind != Behaviour::Both) else { continue };
        let tension_only = s.kind == Behaviour::TensionOnly;
        if !slack.springs.contains(sn) {
            let axial = r.spring_axial.get(sn).copied().unwrap_or(0.0);
            if (tension_only && axial > stol) || (!tension_only && axial < -stol) {
                slack.springs.insert(sn.clone());
                changed = true;
            }
        } else {
            let (ui, uj) = (disp(&s.i), disp(&s.j));
            // Compression-positive, from the end displacements.
            let n = -s.k * (0..3).map(|c| t[0][c] * (uj[c] - ui[c])).sum::<f64>();
            if (tension_only && n < -stol) || (!tension_only && n > stol) {
                slack.springs.remove(sn);
                changed = true;
            }
        }
    }

    for (mn, m) in model.members.iter().filter(|(_, m)| m.kind != Behaviour::Both) {
        let tension_only = m.kind == Behaviour::TensionOnly;
        if !slack.members.contains(mn) {
            let v = member_view(r, model, name, mn)?;
            if (tension_only && v.max_axial() > mtol) || (!tension_only && v.min_axial() < -mtol) {
                slack.members.insert(mn.clone());
                changed = true;
            }
        } else {
            let (Some(ni), Some(nj)) = (model.nodes.get(&m.i), model.nodes.get(&m.j)) else { continue };
            let (Some(mat), Some(sec)) = (model.materials.get(&m.material), model.sections.get(&m.section)) else { continue };
            let g = member_geom([ni.x, ni.y, ni.z], [nj.x, nj.y, nj.z], m)?;
            // Local x displacement of a flexible end: node translation + rotation × offset.
            let end = |n: &str, off: [f64; 3]| {
                let u = disp(n);
                let o = cross([u[3], u[4], u[5]], off);
                (0..3).map(|c| g.t[0][c] * (u[c] + o[c])).sum::<f64>()
            };
            let n = -sec.a * mat.e / g.len * (end(&m.j, m.offset_j) - end(&m.i, m.offset_i));
            if (tension_only && n < -mtol) || (!tension_only && n > mtol) {
                slack.members.remove(mn);
                changed = true;
            }
        }
    }
    Ok(changed)
}

/// Each part's elastic axial force (tension positive) for the full displacement vector `d`: the force
/// at the j end along local x of `K_e·d`, 0 for springs, shells and slack pieces. PyNite's
/// `FEModel3D.Kg` takes EA/L (d_j - d_i), the same for a piece without an axial release; this way an
/// axial release or a rigid end offset gives the force the piece really carries.
fn piece_axial(asm: &Assembly, slack: &Slack, d: &[f64]) -> Vec<f64> {
    asm.parts
        .iter()
        .map(|q| match q.el.member() {
            Some(m) if !slack.part(q) => {
                let (gs, k) = (q.dofs(&asm.map), q.el.k_global());
                let w = gs.len();
                let f = |r: usize| -> f64 { gs.iter().enumerate().map(|(c, &g)| k.get(r * w + c).copied().unwrap_or(0.0) * at(d, g)).sum() };
                (0..3).map(|c| m.geom.t[0][c] * f(6 + c)).sum()
            }
            _ => 0.0,
        })
        .collect()
}

/// Solves one combination with `lin`'s factor. `axial` (per part, tension positive) is the axial force
/// `lin`'s geometric stiffness was built from (P-Delta): it enters the known-displacement term, and the
/// element forces then add the geometric stiffness for each piece's axial force from *these*
/// displacements, as `Member3D.f` recomputes it. Also returns the full displacement vector.
fn solve_combo(model: &Model, lin: &Linear, combo: &Combo, slack: &Slack, axial: Option<&[f64]>) -> Result<(ComboResults, Vec<f64>), StructError> {
    let asm = lin.asm;
    let loads = combo_loads(model, asm, combo)?;
    let (p, fers, fer) = (&loads.p, &loads.fers, &loads.fer);
    let ndof = asm.known.len();
    let dofs: Vec<Vec<usize>> = asm.parts.iter().map(|q| q.dofs(&asm.map)).collect();
    // Element node forces K_e·d (+ FER) for a full displacement vector; a slack element's K is 0.
    let element_forces_with = |d: &[f64], with_fer: bool, axial: Option<&[f64]>| -> Vec<Vec<f64>> {
        asm.parts
            .iter()
            .enumerate()
            .zip(&dofs)
            .zip(fers)
            .map(|(((i, q), gs), fe)| {
                let off = slack.part(q);
                let k = q.k_with(axial.and_then(|a| a.get(i).copied()).unwrap_or(0.0));
                let w = gs.len();
                (0..w)
                    .map(|r| {
                        let kd: f64 =
                            if off { 0.0 } else { gs.iter().enumerate().map(|(c, &g)| k.get(r * w + c).copied().unwrap_or(0.0) * at(d, g)).sum() };
                        kd + if with_fer { fe.get(r).copied().unwrap_or(0.0) } else { 0.0 }
                    })
                    .collect()
            })
            .collect()
    };

    let element_forces = |d: &[f64], with_fer: bool| element_forces_with(d, with_fer, axial);

    // Known displacements, and K12·D2 moved to the right-hand side (`analyze_linear`).
    let mut d: Vec<f64> = asm.known.iter().map(|k| k.unwrap_or(0.0)).collect();
    let mut k12d2 = vec![0.0; ndof];
    if d.iter().any(|x| *x != 0.0) {
        for (f, gs) in element_forces(&d, false).iter().zip(&dofs) {
            for (&g, x) in gs.iter().zip(f) {
                add_at(&mut k12d2, g, *x);
            }
        }
    }
    let rhs: Vec<f64> = asm.unknowns.iter().map(|&g| at(p, g) - at(fer, g) - at(&k12d2, g)).collect();
    for (&g, x) in asm.unknowns.iter().zip(lin.factor.solve(&rhs)) {
        if let Some(y) = d.get_mut(g) {
            *y = x;
        }
    }

    let after = axial.map(|_| piece_axial(asm, slack, &d));
    let forces = match &after {
        Some(a) => element_forces_with(&d, true, Some(a)),
        None => element_forces(&d, true),
    };
    let results = collect(asm, &loads, &d, &forces, slack);
    Ok((results, d))
}

/// One combination's node loads and fixed-end reactions, per global DOF (`p`, `fer`) and per part
/// (`fers`, in `Part::dofs` order).
pub(crate) struct Loads {
    pub p: Vec<f64>,
    pub fers: Vec<Vec<f64>>,
    pub fer: Vec<f64>,
}

pub(crate) fn combo_loads(model: &Model, asm: &Assembly, combo: &Combo) -> Result<Loads, StructError> {
    let map = &asm.map;
    let ndof = asm.known.len();
    let mut p = vec![0.0; ndof];
    for l in &model.node_loads {
        if let (Some(f), Some(&n)) = (combo.factors.get(&l.case), map.node_index.get(&l.node)) {
            add_at(&mut p, map.dof(n, l.dof), f * l.p);
        }
    }
    let mut fers = Vec::with_capacity(asm.parts.len());
    let mut fer = vec![0.0; ndof];
    for q in &asm.parts {
        let f = q.el.fer_global(model, combo)?;
        for (&g, x) in q.dofs(map).iter().zip(&f) {
            add_at(&mut fer, g, *x);
        }
        fers.push(f);
    }
    Ok(Loads { p, fers, fer })
}

/// The results of a solved state: the full displacement vector `d` and each part's node forces
/// (`K d + FER`, global, in `Part::dofs` order) under `loads`.
pub(crate) fn collect(asm: &Assembly, loads: &Loads, d: &[f64], forces: &[Vec<f64>], slack: &Slack) -> ComboResults {
    let (p, fer) = (&loads.p, &loads.fer);
    let spring_k = asm.spring_k_for(slack);
    let map = &asm.map;
    let ndof = asm.known.len();
    let mut f_sum = vec![0.0; ndof];
    for (f, q) in forces.iter().zip(&asm.parts) {
        let gs = q.dofs(map);
        for (&g, x) in gs.iter().zip(f) {
            add_at(&mut f_sum, g, *x);
        }
    }

    let mut displacements = BTreeMap::new();
    let mut reactions = BTreeMap::new();
    let mut statics = StaticsSum::default();
    // Moments are taken about the centre of the nodes' bounding box, so a model far from the
    // origin doesn't inflate the moment residual; L_ref is the box diagonal (at least 1).
    let (centre, l_ref) = {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for c in &asm.coords {
            for k in 0..3 {
                lo[k] = lo[k].min(c[k]);
                hi[k] = hi[k].max(c[k]);
            }
        }
        let centre = [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0, (lo[2] + hi[2]) / 2.0];
        let diag = norm([hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]);
        if diag.is_finite() { (centre, diag.max(1.0)) } else { ([0.0; 3], 1.0) }
    };
    for (n, name) in map.node_names.iter().enumerate() {
        let g = |k: usize| map.dof(n, k);
        let mut disp = [0.0; 6];
        let mut applied = [0.0; 6];
        let mut rxn = [0.0; 6];
        let mut has_reaction = false;
        for k in 0..6 {
            disp[k] = at(d, g(k));
            applied[k] = at(p, g(k)) - at(fer, g(k));
            // `_calc_reactions`: element forces minus node loads at held DOFs; -k·D for a spring
            // alone (a held DOF's total already includes its spring).
            let held = asm.known.get(g(k)).is_some_and(Option::is_some);
            let k_spring = at(&spring_k, g(k));
            if held {
                rxn[k] = at(&f_sum, g(k)) - at(p, g(k));
            } else if k_spring != 0.0 {
                rxn[k] = -k_spring * disp[k];
            }
            has_reaction |= held || at(&asm.spring_k, g(k)) != 0.0;
        }
        let c = asm.coords.get(n).copied().unwrap_or(centre);
        let pos = [c[0] - centre[0], c[1] - centre[1], c[2] - centre[2]];
        statics.add(pos, &applied, l_ref);
        statics.add(pos, &rxn, l_ref);
        displacements.insert(name.clone(), disp);
        if has_reaction {
            reactions.insert(name.clone(), rxn);
        }
    }

    let mut segment_end_forces: BTreeMap<String, Vec<(f64, [f64; 12])>> = BTreeMap::new();
    let mut segment_nodes: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut spring_axial = BTreeMap::new();
    for (q, f) in asm.parts.iter().zip(forces) {
        match (&q.kind, q.el.member()) {
            (Kind::Sub { member, x0 }, Some(mf)) => {
                // Node forces back to the member ends (moment -= o × F), then local axes: this is
                // f = k d + fer (`Member3D.f`), since the node forces are A Tᵀ (k d + fer).
                let mut ends = f.clone();
                for (e, o) in [mf.offset_i, mf.offset_j].iter().enumerate() {
                    let b = e * 6;
                    let c = cross(*o, [at(f, b), at(f, b + 1), at(f, b + 2)]);
                    for (k, ck) in c.iter().enumerate() {
                        add_at(&mut ends, b + 3 + k, -ck);
                    }
                }
                let local = to_local(&mf.geom.t, &ends);
                segment_end_forces.entry(member.clone()).or_default().push((*x0, local));
                let names = segment_nodes.entry(member.clone()).or_default();
                let name = |n: usize| map.node_names.get(n).cloned().unwrap_or_default();
                let ends = q.el.nodes();
                if names.is_empty() {
                    names.push(name(ends.first().copied().unwrap_or(usize::MAX)));
                }
                names.push(name(ends.get(1).copied().unwrap_or(usize::MAX)));
            }
            (Kind::Spring { name, t }, _) => {
                spring_axial.insert(name.clone(), to_local(t, f)[0]);
            }
            _ => {}
        }
    }
    let member_end_forces = segment_end_forces
        .iter()
        .filter_map(|(name, segs)| {
            let (first, last) = (segs.first()?.1, segs.last()?.1);
            let mut f = [0.0; 12];
            f[..6].copy_from_slice(&first[..6]);
            f[6..].copy_from_slice(&last[6..]);
            Some((name.clone(), f))
        })
        .collect();

    ComboResults {
        displacements,
        reactions,
        member_end_forces,
        segment_end_forces,
        segment_nodes,
        spring_axial,
        statics: statics.finish(l_ref),
        inactive_members: slack.members.iter().cloned().collect(),
        inactive_springs: slack.springs.iter().cloned().collect(),
        iterations: 1,
        missing_cases: Vec::new(),
        p_delta: false,
    }
}

/// Running sums for `_check_statics`: force and moment about the bounding-box centre, and the
/// largest load or reaction at a node (force, or moment / L_ref) as the scale. Reactions count in
/// the scale so a combination with only enforced displacements (no applied load) still has one.
/// As in PyNite, a member or pressure load enters as -FER, the same node forces the solve used, so
/// the check shows a solve or reaction error but cannot catch a member load lost before the FER.
#[derive(Default)]
struct StaticsSum {
    force: [f64; 3],
    moment: [f64; 3],
    scale: f64,
}

impl StaticsSum {
    fn add(&mut self, pos: [f64; 3], v: &[f64; 6], l_ref: f64) {
        let f = [v[0], v[1], v[2]];
        let r = cross(pos, f);
        for k in 0..3 {
            self.force[k] += f[k];
            self.moment[k] += v[3 + k] + r[k];
        }
        self.scale = self.scale.max(norm(f)).max(norm([v[3], v[4], v[5]]) / l_ref);
    }

    fn finish(self, l_ref: f64) -> Statics {
        let residual = norm(self.force).max(norm(self.moment) / l_ref);
        let relative = if self.scale > 0.0 { residual / self.scale } else { residual };
        Statics { force: self.force, moment: self.moment, relative }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// test_springs.py::test_spring_elements: PyNite compares the global stiffness matrix at the DX
    /// DOFs of nodes 1, 2, 3, 4 with `np.array_equal`.
    #[test]
    fn spring_elements_global_stiffness() {
        let mut m = Model::default();
        for (n, x) in [("1", 0.0), ("2", 30.0), ("3", 10.0), ("4", 20.0)] {
            m.nodes.insert(n.into(), Node { x, y: 0.0, z: 0.0 });
        }
        for (name, i, j, k) in [("S1", "1", "3", 1000.0), ("S2", "3", "4", 2000.0), ("S3", "4", "2", 3000.0)] {
            m.springs.insert(name.into(), Spring { i: i.into(), j: j.into(), k, kind: Behaviour::Both });
        }
        let asm = assemble(&m).unwrap();
        let dx: Vec<usize> = (0..4).map(|n| asm.map.dof(n, 0)).collect();
        let mut ke = [[0.0; 4]; 4];
        for p in &asm.parts {
            let (gs, k) = (p.dofs(&asm.map), p.el.k_global());
            for (r, gr) in gs.iter().enumerate() {
                for (c, gc) in gs.iter().enumerate() {
                    if let (Some(a), Some(b)) = (dx.iter().position(|g| g == gr), dx.iter().position(|g| g == gc)) {
                        ke[a][b] += k[r * gs.len() + c];
                    }
                }
            }
        }
        let want = [[1000.0, 0.0, -1000.0, 0.0], [0.0, 3000.0, 0.0, -3000.0], [-1000.0, 0.0, 3000.0, -2000.0], [0.0, -3000.0, -2000.0, 5000.0]];
        assert_eq!(ke, want);
    }
}
