//! Analysis results: plain data per load combination (new code; PyNite writes its results onto its
//! nodes and members instead), and [`MemberView`], the internal forces and deflections along a
//! member, adapted from PyNite `PhysMember.py` and `Member3D.py` (shear, moment, torque, axial,
//! deflection and their maxima, arrays and `find_member`; MIT, see the notice in `lib.rs`).

use std::collections::BTreeMap;
use std::marker::PhantomData;
use std::sync::Arc;

use crate::beam_seg::{BeamSeg, Segments, SubInput, r10, segment_member};
use crate::error::StructError;
use crate::fer::{fer_unc, member_loads};
use crate::member::{MemberGeom, member_geom};
use crate::model::{Combo, DEFAULT_CASE, Model};

/// Everything [`analyze`](crate::analyze) found. It keeps a copy of the analysed model, so the
/// views ([`Results::member`], [`Results::quad`], [`Results::plate`]) never read a model the
/// caller has changed since.
#[derive(Clone, Debug, PartialEq)]
pub struct Results {
    pub combos: BTreeMap<String, ComboOutcome>,
    /// Load cases named by a load entry that no selected combination uses, sorted.
    pub unused_cases: Vec<String>,
    model: Arc<Model>,
}

#[allow(clippy::large_enum_variant)] // one per combination, matched by value everywhere; boxing would change the public API
#[derive(Clone, Debug, PartialEq)]
pub enum ComboOutcome {
    Solved(ComboResults),
    Failed(StructError),
}

#[derive(Clone, Debug, PartialEq)]
pub struct ComboResults {
    /// Per node, global DX DY DZ RX RY RZ.
    pub displacements: BTreeMap<String, [f64; 6]>,
    /// Per supported, enforced or spring-supported node, global (zero at its other DOFs).
    pub reactions: BTreeMap<String, [f64; 6]>,
    /// Per physical member, local end forces `k d + fer` at its two physical ends.
    pub member_end_forces: BTreeMap<String, [f64; 12]>,
    /// Per physical member: each sub-member's start position along it and local end forces.
    pub(crate) segment_end_forces: BTreeMap<String, Vec<(f64, [f64; 12])>>,
    /// Per physical member: the node at each sub-member start, then the end node (one more than
    /// `segment_end_forces` has), so a sub-member end displacements can be read from `displacements`.
    pub(crate) segment_nodes: BTreeMap<String, Vec<String>>,
    /// Per spring, axial force (positive in compression).
    pub spring_axial: BTreeMap<String, f64>,
    pub statics: Statics,
    /// Physical members that carry nothing in the final state (a slack tension- or compression-only
    /// member): zero stiffness, so their end forces are their fixed-end reactions, and they stay
    /// straight between their end nodes.
    pub inactive_members: Vec<String>,
    /// Springs that carry nothing in the final state (axial force 0).
    pub inactive_springs: Vec<String>,
    /// Tension/compression iterations done for this combination (1 for a linear analysis); a P-Delta
    /// iteration is two solves.
    pub iterations: u32,
    /// Load cases this combination names (in its factors) that no load entry uses, sorted: they
    /// add nothing, which is usually a misspelt case name.
    pub missing_cases: Vec<String>,
    /// Second-order results (`Settings::p_delta`): end forces include the geometric stiffness, and
    /// moments, slopes and deflections along a member include P-little-delta, as in PyNite.
    pub p_delta: bool,
}

/// Loads plus reactions, which should sum to zero. `relative` = max(|force|, |moment| / L_ref)
/// over the largest load or reaction (forces, and moments / L_ref), where L_ref is the diagonal
/// of the nodes' bounding box (at least 1). Moments are about the centre of that box.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Statics {
    pub force: [f64; 3],
    pub moment: [f64; 3],
    pub relative: f64,
}

/// A local member axis. PyNite's direction names map onto it: shear `'Fy'`, `'Fz'` are
/// `shear(Axis::Y | Axis::Z)`, moments `'My'`, `'Mz'` are `moment(Axis::Y | Axis::Z)` (moment
/// about that axis), deflections `'dx'`, `'dy'`, `'dz'` are `deflection(Axis::X | Axis::Y | Axis::Z)`.
/// `Axis::X` has no shear or moment: those return NaN.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    X,
    Y,
    Z,
}

/// One sub-member (a piece of the physical member between two nodes) with its segments.
struct Sub {
    x0: f64,
    len: f64,
    segs: Segments,
    /// Local end displacements of the flexible ends.
    d: [f64; 12],
    /// `false` for a slack member: no internal forces, deflection is the chord.
    active: bool,
}

/// Internal forces and deflections along one physical member for one combination, as PyNite's
/// `PhysMember` reports them. Positions `x` are measured along the flexible length from the start
/// and clamped to it; signs are PyNite's (axial force positive in compression, `Mz` negative when
/// the member sags under a downward load). At an exact interior split node, values are taken at the
/// start of the following sub-member (PyNite's choice there depends on float noise).
pub struct MemberView<'a> {
    len: f64,
    subs: Vec<Sub>,
    _results: PhantomData<&'a Results>,
}

fn invalid<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// Global 12-vector to local axes, per 3-DOF group.
fn local12(t: &[[f64; 3]; 3], g: &[f64; 12]) -> [f64; 12] {
    let mut l = [0.0; 12];
    for (r, x) in l.iter_mut().enumerate() {
        let b = r / 3 * 3;
        *x = (0..3).map(|c| t.get(r % 3).map_or(0.0, |row| row[c]) * g.get(b + c).copied().unwrap_or(0.0)).sum();
    }
    l
}

impl Results {
    pub(crate) fn new(combos: BTreeMap<String, ComboOutcome>, unused_cases: Vec<String>, model: Model) -> Self {
        Results { combos, unused_cases, model: Arc::new(model) }
    }

    /// The model that was analysed.
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// The solved combination `combo` (`Err` names why there is none).
    pub(crate) fn solved(&self, combo: &str) -> Result<&ComboResults, StructError> {
        match self.combos.get(combo) {
            Some(ComboOutcome::Solved(c)) => Ok(c),
            Some(ComboOutcome::Failed(e)) => invalid(format!("combination {combo} failed: {e}")),
            None => invalid(format!("combination {combo} was not solved")),
        }
    }

    /// The results along `member` for `combo`.
    pub fn member(&self, combo: &str, member: &str) -> Result<MemberView<'_>, StructError> {
        member_view(self.solved(combo)?, &self.model, combo, member)
    }
}

/// The results along `member` in the solved combination `c` (named `combo`).
pub(crate) fn member_view<'a>(c: &'a ComboResults, model: &'a Model, combo: &str, member: &str) -> Result<MemberView<'a>, StructError> {
    let default_combo;
    let cdef = match model.combos.get(combo) {
        Some(k) => k,
        None if model.combos.is_empty() && combo == "Combo 1" => {
            default_combo = Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), 1.0)]), tags: vec![] };
            &default_combo
        }
        None => return invalid(format!("combination {combo} is not in the model")),
    };
    let m = model.members.get(member).ok_or_else(|| StructError::Invalid { what: format!("member {member} does not exist") })?;
    let (Some(sub_forces), Some(names)) = (c.segment_end_forces.get(member), c.segment_nodes.get(member)) else {
        return invalid(format!("member {member} has no results in combination {combo}"));
    };
    let (Some(mat), Some(sec)) = (model.materials.get(&m.material), model.sections.get(&m.section)) else {
        return invalid(format!("member {member} names a material or section that does not exist"));
    };
    let node = |n: &str| model.nodes.get(n).map(|p| [p.x, p.y, p.z]).ok_or_else(|| StructError::Invalid { what: format!("node {n} does not exist") });
    let geom = member_geom(node(&m.i)?, node(&m.j)?, m)?;
    let loads = member_loads(model, member)?;
    let disp = |n: &str| c.displacements.get(n).copied().ok_or_else(|| StructError::Invalid { what: format!("no displacement for node {n}") });

    let mut subs = Vec::with_capacity(sub_forces.len());
    for (k, (x0, f)) in sub_forces.iter().enumerate() {
        let x1 = sub_forces.get(k + 1).map_or(geom.len, |s| s.0);
        let (Some(a), Some(b)) = (names.get(k), names.get(k + 1)) else {
            return invalid(format!("member {member}: sub-member nodes are missing"));
        };
        // Flexible-end displacement = node translation + theta x offset (rigid end offsets).
        let mut dg = [0.0; 12];
        for (end, (n, off)) in [(a, if k == 0 { m.offset_i } else { [0.0; 3] }), (b, if k + 1 == sub_forces.len() { m.offset_j } else { [0.0; 3] })]
            .into_iter()
            .enumerate()
        {
            let u = disp(n)?;
            let o = cross([u[3], u[4], u[5]], off);
            for q in 0..6 {
                dg[end * 6 + q] = u[q] + if q < 3 { o[q] } else { 0.0 };
            }
        }
        let g = MemberGeom { len: x1 - x0, t: geom.t };
        let sl = loads.slice(*x0, x1);
        let fer = fer_unc(&sl, &g, cdef)?;
        let d = local12(&geom.t, &dg);
        let segs = segment_member(&SubInput {
            len: g.len,
            t: &geom.t,
            loads: &sl,
            combo: cdef,
            f,
            fer: &fer,
            d: &d,
            e: mat.e,
            section: sec,
            p_delta: c.p_delta,
        });
        subs.push(Sub { x0: *x0, len: g.len, segs, d, active: !c.inactive_members.iter().any(|n| n == member) });
    }
    Ok(MemberView { len: geom.len, subs, _results: PhantomData })
}

/// The segment of `segs` holding `x` (PyNite's rounding rule), the last one at the end.
fn pick(segs: &[BeamSeg], x: f64) -> Option<&BeamSeg> {
    segs.iter().find(|s| r10(x) >= r10(s.x1) && r10(x) < r10(s.x2)).or_else(|| segs.last())
}

/// Transverse direction (shear, deflection): y uses the z-plane segments, z the y-plane ones.
fn trans(s: &Sub, dir: Axis) -> Option<&[BeamSeg]> {
    match dir {
        Axis::X => None,
        Axis::Y => Some(&s.segs.z),
        Axis::Z => Some(&s.segs.y),
    }
}

/// Moment about an axis: about y uses the y-plane segments, about z the z-plane ones.
fn about(s: &Sub, dir: Axis) -> Option<&[BeamSeg]> {
    match dir {
        Axis::X => None,
        Axis::Y => Some(&s.segs.y),
        Axis::Z => Some(&s.segs.z),
    }
}

/// Deflection of one sub-member at local `xl`.
fn sub_deflection(s: &Sub, dir: Axis, xl: f64) -> f64 {
    if !s.active {
        // A slack member rides along with its end nodes: the chord (PyNite issue 317).
        let k = match dir {
            Axis::X => 0,
            Axis::Y => 1,
            Axis::Z => 2,
        };
        return s.d[k] + (s.d[k + 6] - s.d[k]) / s.len * xl;
    }
    let seg = |segs: &[BeamSeg], f: fn(&BeamSeg, f64) -> f64| pick(segs, xl).map_or(f64::NAN, |g| f(g, xl - g.x1));
    match dir {
        Axis::X => seg(&s.segs.z, BeamSeg::axial_deflection),
        Axis::Y => seg(&s.segs.z, BeamSeg::deflection),
        Axis::Z => seg(&s.segs.y, BeamSeg::deflection),
    }
}

impl MemberView<'_> {
    /// Flexible length (between the rigid end offsets).
    pub fn length(&self) -> f64 {
        self.len
    }

    /// The sub-member holding `x` and `x` measured from its start; `None` for NaN.
    fn locate(&self, x: f64) -> Option<(&Sub, f64)> {
        if x.is_nan() {
            return None;
        }
        let x = x.clamp(0.0, self.len);
        let n = self.subs.len();
        let k = (0..n).find(|&k| self.subs.get(k + 1).is_none_or(|next| x < next.x0)).unwrap_or(0);
        let s = self.subs.get(k)?;
        Some((s, (x - s.x0).clamp(0.0, s.len)))
    }

    fn at(&self, x: f64, f: impl Fn(&Sub, f64) -> f64) -> f64 {
        self.locate(x).map_or(f64::NAN, |(s, xl)| f(s, xl))
    }

    fn eval(&self, x: f64, segs: impl Fn(&Sub) -> Option<&[BeamSeg]>, f: fn(&BeamSeg, f64) -> f64) -> f64 {
        self.at(x, |s, xl| segs(s).and_then(|v| pick(v, xl)).map_or(f64::NAN, |g| f(g, xl - g.x1)))
    }

    /// Axial force, positive in compression.
    pub fn axial(&self, x: f64) -> f64 {
        self.eval(x, |s| Some(&s.segs.z), BeamSeg::axial)
    }

    pub fn torque(&self, x: f64) -> f64 {
        self.at(x, |s, xl| pick(&s.segs.x, xl).map_or(f64::NAN, |g| g.t1))
    }

    /// Shear along local `dir` (PyNite `'Fy'`, `'Fz'`).
    pub fn shear(&self, dir: Axis, x: f64) -> f64 {
        self.eval(x, |s| trans(s, dir), BeamSeg::shear)
    }

    /// Moment about local `dir` (PyNite `'My'`, `'Mz'`).
    pub fn moment(&self, dir: Axis, x: f64) -> f64 {
        self.eval(x, |s| about(s, dir), BeamSeg::moment)
    }

    /// Deflection along local `dir` (PyNite `'dx'`, `'dy'`, `'dz'`).
    pub fn deflection(&self, dir: Axis, x: f64) -> f64 {
        self.at(x, |s, xl| sub_deflection(s, dir, xl))
    }

    /// Deflection relative to the chord between the ends of the sub-member holding `x`, as PyNite
    /// does (`PhysMember.rel_deflection` returns the sub-member's). For a member no node splits
    /// that is the member chord; at a split node it is 0.
    pub fn rel_deflection(&self, dir: Axis, x: f64) -> f64 {
        self.at(x, |s, xl| {
            let k = match dir {
                Axis::X => 0,
                Axis::Y => 1,
                Axis::Z => 2,
            };
            let (di, dj) = (s.d[k], s.d[k + 6]);
            sub_deflection(s, dir, xl) - (di + (dj - di) / s.len * xl)
        })
    }

    fn extreme(&self, segs: impl Fn(&Sub) -> Option<&[BeamSeg]>, range: fn(&BeamSeg) -> (f64, f64)) -> (f64, f64) {
        let mut out = (f64::INFINITY, f64::NEG_INFINITY);
        for g in self.subs.iter().filter_map(&segs).flatten() {
            let (lo, hi) = range(g);
            out = (out.0.min(lo), out.1.max(hi));
        }
        if out.0 > out.1 { (f64::NAN, f64::NAN) } else { out }
    }

    pub fn max_axial(&self) -> f64 {
        self.extreme(|s| Some(&s.segs.z), BeamSeg::axial_range).1
    }
    pub fn min_axial(&self) -> f64 {
        self.extreme(|s| Some(&s.segs.z), BeamSeg::axial_range).0
    }
    pub fn max_torque(&self) -> f64 {
        self.extreme(|s| Some(&s.segs.x), |g| (g.t1, g.t1)).1
    }
    pub fn min_torque(&self) -> f64 {
        self.extreme(|s| Some(&s.segs.x), |g| (g.t1, g.t1)).0
    }
    pub fn max_shear(&self, dir: Axis) -> f64 {
        self.extreme(|s| trans(s, dir), BeamSeg::shear_range).1
    }
    pub fn min_shear(&self, dir: Axis) -> f64 {
        self.extreme(|s| trans(s, dir), BeamSeg::shear_range).0
    }
    pub fn max_moment(&self, dir: Axis) -> f64 {
        self.extreme(|s| about(s, dir), BeamSeg::moment_range).1
    }
    pub fn min_moment(&self, dir: Axis) -> f64 {
        self.extreme(|s| about(s, dir), BeamSeg::moment_range).0
    }

    /// PyNite samples a deflection curve (100 points per sub-member, ends included).
    fn deflection_range(&self, dir: Axis) -> (f64, f64) {
        let mut out = (f64::INFINITY, f64::NEG_INFINITY);
        for s in &self.subs {
            for i in 0..100 {
                let v = sub_deflection(s, dir, s.len * i as f64 / 99.0);
                out = (out.0.min(v), out.1.max(v));
            }
        }
        if out.0 > out.1 { (f64::NAN, f64::NAN) } else { out }
    }
    pub fn max_deflection(&self, dir: Axis) -> f64 {
        self.deflection_range(dir).1
    }
    pub fn min_deflection(&self, dir: Axis) -> f64 {
        self.deflection_range(dir).0
    }

    /// `n` (clamped to 2..=10 000) evenly spaced stations from 0 to the length, with `f` at each.
    fn array(&self, n: usize, f: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
        let n = n.clamp(2, 10_000);
        (0..n)
            .map(|i| {
                let x = if i + 1 == n { self.len } else { self.len * i as f64 / (n - 1) as f64 };
                (x, f(x))
            })
            .collect()
    }
    pub fn axial_array(&self, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.axial(x))
    }
    pub fn torque_array(&self, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.torque(x))
    }
    pub fn shear_array(&self, dir: Axis, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.shear(dir, x))
    }
    pub fn moment_array(&self, dir: Axis, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.moment(dir, x))
    }
    pub fn deflection_array(&self, dir: Axis, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.deflection(dir, x))
    }
    pub fn rel_deflection_array(&self, dir: Axis, n: usize) -> Vec<(f64, f64)> {
        self.array(n, |x| self.rel_deflection(dir, x))
    }
}
