//! Linear analysis, adapted from PyNite `FEModel3D.py` (`analyze_linear`) and `Analysis.py`
//! (`_prepare_model`, `_identify_combos`, `_calc_reactions`, `_check_statics`); MIT, see the notice
//! in `lib.rs`.
//!
//! New code: one outcome per combination, and the statics check as a number (`Statics`).

use std::collections::{BTreeMap, BTreeSet};

use crate::assemble::{Assembly, Kind, assemble};
use crate::error::StructError;
use crate::member::{Element, cross};
use crate::model::*;
use crate::results::*;
use crate::skyline::Factor;

/// Statics residual limit, relative (claude_fusion's balance limit).
const STATICS_LIMIT: f64 = 1e-6;

/// The factored stiffness of a model. Kept whole so the stability check (Task 7) can turn the
/// factor's zero pivots into named free motions (`factor.null_vector`, `asm.unknowns`, `asm.map`).
pub(crate) struct Linear {
    pub asm: Assembly,
    pub factor: Factor,
}

impl Linear {
    pub(crate) fn new(model: &Model) -> Result<Linear, StructError> {
        let asm = assemble(model)?;
        let factor = asm.factor()?;
        Ok(Linear { asm, factor })
    }

    fn unstable(&self) -> bool {
        self.factor.zero_pivot_count > 0 || self.factor.non_finite
    }
}

/// The combinations to solve: all, or those tagged with any of `settings.combo_tags`
/// (`_identify_combos`). With none defined, PyNite's "Combo 1" = 1.0 × "Case 1".
fn select_combos(model: &Model, settings: &Settings) -> BTreeMap<String, Combo> {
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

fn unused_cases(model: &Model, combos: &BTreeMap<String, Combo>) -> Vec<String> {
    let named: BTreeSet<&String> = model
        .node_loads
        .iter()
        .map(|l| &l.case)
        .chain(model.member_point_loads.iter().map(|l| &l.case))
        .chain(model.member_dist_loads.iter().map(|l| &l.case))
        .chain(model.self_weight.iter().map(|l| &l.case))
        .collect();
    named.into_iter().filter(|c| !combos.values().any(|k| k.factors.contains_key(*c))).cloned().collect()
}

/// Solves every selected combination. `Err` only for an invalid or too large model.
pub fn analyze(model: &Model, settings: &Settings) -> Result<Results, StructError> {
    model.validate()?;
    let lin = Linear::new(model)?;
    let combos = select_combos(model, settings);
    let unused_cases = unused_cases(model, &combos);
    let mut out = BTreeMap::new();
    for (name, combo) in &combos {
        let outcome = if lin.unstable() {
            ComboOutcome::Failed(StructError::Unstable { motions: vec![] })
        } else {
            match solve_combo(model, &lin, combo) {
                // An overflowing load or factor: finite input, NaN/inf output.
                Ok(r) if !all_finite(&r) => ComboOutcome::Failed(StructError::Invalid {
                    what: format!("combination {name} gave non-finite results; are the loads or stiffnesses out of range?"),
                }),
                Ok(r) if settings.statics_is_error && !(r.statics.relative <= STATICS_LIMIT) => {
                    ComboOutcome::Failed(StructError::Statics { combo: name.clone(), relative: r.statics.relative })
                }
                Ok(r) => ComboOutcome::Solved(r),
                Err(e) => ComboOutcome::Failed(e),
            }
        };
        out.insert(name.clone(), outcome);
    }
    Ok(Results { combos: out, unused_cases })
}

fn all_finite(r: &ComboResults) -> bool {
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

fn at(v: &[f64], g: usize) -> f64 {
    v.get(g).copied().unwrap_or(0.0)
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Rows of `t` applied to the three 3-DOF groups of a 12-vector (global to local).
fn to_local(t: &[[f64; 3]; 3], g: &[f64]) -> [f64; 12] {
    let mut l = [0.0; 12];
    for (r, x) in l.iter_mut().enumerate() {
        let b = r / 3 * 3;
        *x = (0..3).map(|c| t[r % 3][c] * at(g, b + c)).sum();
    }
    l
}

fn solve_combo(model: &Model, lin: &Linear, combo: &Combo) -> Result<ComboResults, StructError> {
    let asm = &lin.asm;
    let map = &asm.map;
    let ndof = asm.known.len();
    let mut p = vec![0.0; ndof];
    for l in &model.node_loads {
        if let (Some(f), Some(&n)) = (combo.factors.get(&l.case), map.node_index.get(&l.node)) {
            add_at(&mut p, map.dof(n, l.dof), f * l.p);
        }
    }
    let dofs: Vec<Vec<usize>> = asm.parts.iter().map(|q| q.dofs(map)).collect();
    let mut fers = Vec::with_capacity(asm.parts.len());
    let mut fer = vec![0.0; ndof];
    for (q, gs) in asm.parts.iter().zip(&dofs) {
        let f = q.el.fer_global(model, combo)?;
        for (&g, x) in gs.iter().zip(&f) {
            add_at(&mut fer, g, *x);
        }
        fers.push(f);
    }
    // Element node forces K_e·d (+ FER) for a full displacement vector.
    let element_forces = |d: &[f64], with_fer: bool| -> Vec<Vec<f64>> {
        asm.parts
            .iter()
            .zip(&dofs)
            .zip(&fers)
            .map(|((q, gs), fe)| {
                let k = q.el.k_global();
                let w = gs.len();
                (0..w)
                    .map(|r| {
                        let kd: f64 = gs.iter().enumerate().map(|(c, &g)| k.get(r * w + c).copied().unwrap_or(0.0) * at(d, g)).sum();
                        kd + if with_fer { fe.get(r).copied().unwrap_or(0.0) } else { 0.0 }
                    })
                    .collect()
            })
            .collect()
    };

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
    let rhs: Vec<f64> = asm.unknowns.iter().map(|&g| at(&p, g) - at(&fer, g) - at(&k12d2, g)).collect();
    for (&g, x) in asm.unknowns.iter().zip(lin.factor.solve(&rhs)) {
        if let Some(y) = d.get_mut(g) {
            *y = x;
        }
    }

    let forces = element_forces(&d, true);
    let mut f_sum = vec![0.0; ndof];
    for (f, gs) in forces.iter().zip(&dofs) {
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
            disp[k] = at(&d, g(k));
            applied[k] = at(&p, g(k)) - at(&fer, g(k));
            // `_calc_reactions`: element forces minus node loads at held DOFs; -k·D for a spring
            // alone (a held DOF's total already includes its spring).
            let held = asm.known.get(g(k)).is_some_and(Option::is_some);
            let k_spring = at(&asm.spring_k, g(k));
            if held {
                rxn[k] = at(&f_sum, g(k)) - at(&p, g(k));
            } else if k_spring != 0.0 {
                rxn[k] = -k_spring * disp[k];
            }
            has_reaction |= held || k_spring != 0.0;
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
    for (q, f) in asm.parts.iter().zip(&forces) {
        match (&q.kind, &q.el.member) {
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
                if names.is_empty() {
                    names.push(name(q.el.nodes[0]));
                }
                names.push(name(q.el.nodes[1]));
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

    Ok(ComboResults {
        displacements,
        reactions,
        member_end_forces,
        segment_end_forces,
        segment_nodes,
        spring_axial,
        statics: statics.finish(l_ref),
        iterations: 1,
    })
}

/// Running sums for `_check_statics`: force and moment about the bounding-box centre, and the
/// largest load or reaction at a node (force, or moment / L_ref) as the scale. Reactions count in
/// the scale so a combination with only enforced displacements (no applied load) still has one; a
/// lost load still shows, since the reactions are then smaller than the loads.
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
