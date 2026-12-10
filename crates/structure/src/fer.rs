//! Member loads and fixed-end reactions, adapted from PyNite `FixedEndReactions.py` (all of it) and
//! `Member3D.py` (`fer`, `_fer_unc`), plus `FEModel3D.py` (`add_member_self_weight`, position rules);
//! MIT, see the notice in `lib.rs`.
//!
//! New code: the load list ([`MemberLoads`]) with self-weight resolved into it, [`MemberLoads::slice`]
//! for sub-members, and position checks that refuse bad input instead of dividing by zero.

#![allow(clippy::needless_range_loop)]

use crate::error::StructError;
use crate::member::{MemberGeom, member_geom, solve};
use crate::model::*;

/// The loads on one member; `len` is the flexible length the positions are measured within.
#[derive(Clone, Debug, Default)]
pub(crate) struct MemberLoads {
    pub point: Vec<MemberPointLoad>,
    pub dist: Vec<MemberDistLoad>,
    /// Used by `slice` to recognise the physical end.
    pub len: f64,
}

fn invalid<T>(what: String) -> Result<T, StructError> {
    Err(StructError::Invalid { what })
}

fn check_point(member: &str, x: f64, len: f64) -> Result<(), StructError> {
    if x.is_finite() && x >= 0.0 && x <= len {
        Ok(())
    } else {
        invalid(format!("member {member}: point load position {x} is outside the member (0 to {len})"))
    }
}

fn check_span(member: &str, dir: LoadDir, x1: f64, x2: f64, len: f64) -> Result<(), StructError> {
    if !matches!(dir, LoadDir::Fx | LoadDir::Fy | LoadDir::Fz | LoadDir::FX | LoadDir::FY | LoadDir::FZ) {
        return invalid(format!("member {member}: a distributed load must be a force, not a moment"));
    }
    if x1.is_finite() && x2.is_finite() && x1 >= 0.0 && x2 <= len && x1 < x2 {
        Ok(())
    } else {
        invalid(format!("member {member}: distributed load must satisfy 0 <= x1 < x2 <= {len}, got x1={x1}, x2={x2}"))
    }
}

fn flexible_len(model: &Model, member: &str) -> Result<f64, StructError> {
    let m = model.members.get(member).ok_or_else(|| StructError::Invalid { what: format!("member {member} does not exist") })?;
    let node = |n: &str| {
        model
            .nodes
            .get(n)
            .map(|p| [p.x, p.y, p.z])
            .ok_or_else(|| StructError::Invalid { what: format!("member {member} names node {n}, which does not exist") })
    };
    Ok(member_geom(node(&m.i)?, node(&m.j)?, m)?.len)
}

/// Load positions of every member load (called by `Model::validate` once members are checked).
pub(crate) fn validate_positions(model: &Model) -> Result<(), StructError> {
    for l in &model.member_point_loads {
        check_point(&l.member, l.x, flexible_len(model, &l.member)?)?;
    }
    for l in &model.member_dist_loads {
        let len = flexible_len(model, &l.member)?;
        check_span(&l.member, l.dir, l.x1.unwrap_or(0.0), l.x2.unwrap_or(len), len)?;
    }
    Ok(())
}

/// The member's point and distributed loads, self-weight included as a uniform global load.
pub(crate) fn member_loads(model: &Model, member: &str) -> Result<MemberLoads, StructError> {
    member_loads_with(model, member, true)
}

/// The member's own point and distributed loads, without self-weight (a modal solve's load mass).
pub(crate) fn member_user_loads(model: &Model, member: &str) -> Result<MemberLoads, StructError> {
    member_loads_with(model, member, false)
}

fn member_loads_with(model: &Model, member: &str, self_weight: bool) -> Result<MemberLoads, StructError> {
    let len = flexible_len(model, member)?;
    let m = model.members.get(member).ok_or_else(|| StructError::Invalid { what: format!("member {member} does not exist") })?;
    let mut out = MemberLoads { len, ..Default::default() };
    for l in model.member_point_loads.iter().filter(|l| l.member == member) {
        check_point(member, l.x, len)?;
        out.point.push(l.clone());
    }
    for l in model.member_dist_loads.iter().filter(|l| l.member == member) {
        let (x1, x2) = (l.x1.unwrap_or(0.0), l.x2.unwrap_or(len));
        check_span(member, l.dir, x1, x2, len)?;
        out.dist.push(MemberDistLoad { x1: Some(x1), x2: Some(x2), ..l.clone() });
    }
    if self_weight && !model.self_weight.is_empty() {
        let rho = model.materials.get(&m.material).map(|x| x.weight_density);
        let a = model.sections.get(&m.section).map(|x| x.a);
        let (Some(rho), Some(a)) = (rho, a) else {
            return invalid(format!("member {member} names a material or section that does not exist"));
        };
        for sw in &model.self_weight {
            let w = sw.factor * rho * a;
            let dir = match sw.dir {
                GlobalDir::FX => LoadDir::FX,
                GlobalDir::FY => LoadDir::FY,
                GlobalDir::FZ => LoadDir::FZ,
            };
            out.dist.push(MemberDistLoad { member: member.to_string(), dir, w1: w, w2: w, x1: Some(0.0), x2: Some(len), case: sw.case.clone() });
        }
    }
    Ok(out)
}

impl MemberLoads {
    /// The loads on `[x0, x1]`, with positions measured from `x0`. A point load at `x0` belongs to
    /// the segment starting there; one at `x1` to the next, except at the physical end.
    pub(crate) fn slice(&self, x0: f64, x1: f64) -> MemberLoads {
        let span = x1 - x0;
        let at_end = x1 >= self.len * (1.0 - 1e-12);
        let point = self
            .point
            .iter()
            .filter(|l| l.x >= x0 && (l.x < x1 || (at_end && l.x <= x1)))
            .map(|l| MemberPointLoad { x: (l.x - x0).clamp(0.0, span), ..l.clone() })
            .collect();
        let mut dist = Vec::new();
        for l in &self.dist {
            let (a, b) = (l.x1.unwrap_or(0.0), l.x2.unwrap_or(self.len));
            let (lo, hi) = (a.max(x0), b.min(x1));
            if !(hi > lo) || !(b > a) {
                continue;
            }
            let w = |x: f64| l.w1 + (l.w2 - l.w1) * (x - a) / (b - a);
            dist.push(MemberDistLoad { w1: w(lo), w2: w(hi), x1: Some(lo - x0), x2: Some(hi - x0), ..l.clone() });
        }
        MemberLoads { point, dist, len: span }
    }
}

type V12 = [f64; 12];

fn add(f: &mut V12, o: V12) {
    for (a, b) in f.iter_mut().zip(o) {
        *a += b;
    }
}

fn v(entries: &[(usize, f64)]) -> V12 {
    let mut f = [0.0; 12];
    for (i, x) in entries {
        f[*i] = *x;
    }
    f
}

fn fer_pt_load(p: f64, x: f64, l: f64, z: bool) -> V12 {
    let b = l - x;
    let s1 = -p * b * b * (l + 2.0 * x) / l.powi(3);
    let m1 = -p * x * b * b / (l * l);
    let s2 = -p * x * x * (l + 2.0 * b) / l.powi(3);
    let m2 = p * x * x * b / (l * l);
    if z { v(&[(2, s1), (4, -m1), (8, s2), (10, -m2)]) } else { v(&[(1, s1), (5, m1), (7, s2), (11, m2)]) }
}

fn fer_moment(m: f64, x: f64, l: f64, y: bool) -> V12 {
    let b = l - x;
    let s = 6.0 * m * x * b / l.powi(3);
    let m1 = m * b * (2.0 * x - b) / (l * l);
    let m2 = m * x * (2.0 * b - x) / (l * l);
    if y { v(&[(2, -s), (4, m1), (8, s), (10, m2)]) } else { v(&[(1, s), (5, m1), (7, -s), (11, m2)]) }
}

fn fer_lin_load(w1: f64, w2: f64, x1: f64, x2: f64, l: f64, z: bool) -> V12 {
    let d = x1 - x2;
    let a = -15.0 * l * w1 * x1 * x1
        - 10.0 * l * w1 * x1 * x2
        - 5.0 * l * w1 * x2 * x2
        - 5.0 * l * w2 * x1 * x1
        - 10.0 * l * w2 * x1 * x2
        - 15.0 * l * w2 * x2 * x2;
    let b8 = 8.0 * w1 * x1.powi(3)
        + 6.0 * w1 * x1 * x1 * x2
        + 4.0 * w1 * x1 * x2 * x2
        + 2.0 * w1 * x2.powi(3)
        + 2.0 * w2 * x1.powi(3)
        + 4.0 * w2 * x1 * x1 * x2
        + 6.0 * w2 * x1 * x2 * x2
        + 8.0 * w2 * x2.powi(3);
    let b12 = 12.0 * w1 * x1.powi(3)
        + 9.0 * w1 * x1 * x1 * x2
        + 6.0 * w1 * x1 * x2 * x2
        + 3.0 * w1 * x2.powi(3)
        + 3.0 * w2 * x1.powi(3)
        + 6.0 * w2 * x1 * x1 * x2
        + 9.0 * w2 * x1 * x2 * x2
        + 12.0 * w2 * x2.powi(3);
    let c = 20.0 * l * l * w1 * x1 + 10.0 * l * l * w1 * x2 + 10.0 * l * l * w2 * x1 + 20.0 * l * l * w2 * x2
        - 30.0 * l * w1 * x1 * x1
        - 20.0 * l * w1 * x1 * x2
        - 10.0 * l * w1 * x2 * x2
        - 10.0 * l * w2 * x1 * x1
        - 20.0 * l * w2 * x1 * x2
        - 30.0 * l * w2 * x2 * x2;
    let f1 = d * (10.0 * l.powi(3) * (w1 + w2) + a + b8) / (20.0 * l.powi(3));
    let m1 = d * (c + b12) / (60.0 * l * l);
    let f2 = -d * (a + b8) / (20.0 * l.powi(3));
    let m2 = d * (a + b12) / (60.0 * l * l);
    if z { v(&[(2, f1), (4, -m1), (8, f2), (10, -m2)]) } else { v(&[(1, f1), (5, m1), (7, f2), (11, m2)]) }
}

fn fer_axial_pt(p: f64, x: f64, l: f64) -> V12 {
    v(&[(0, -p * (l - x) / l), (6, -p * x / l)])
}

fn fer_axial_lin(p1: f64, p2: f64, x1: f64, x2: f64, l: f64) -> V12 {
    let d = x1 - x2;
    v(&[
        (0, d * (3.0 * l * p1 + 3.0 * l * p2 - 2.0 * p1 * x1 - p1 * x2 - p2 * x1 - 2.0 * p2 * x2) / (6.0 * l)),
        (6, d * (2.0 * p1 * x1 + p1 * x2 + p2 * x1 + 2.0 * p2 * x2) / (6.0 * l)),
    ])
}

fn fer_torque(t: f64, x: f64, l: f64) -> V12 {
    v(&[(3, -t * (l - x) / l), (9, -t * x / l)])
}

/// Global vector to local axes (rows of `t` are the local axes).
fn to_local(t: &[[f64; 3]; 3], g: [f64; 3]) -> [f64; 3] {
    let row = |r: &[f64; 3]| r[0] * g[0] + r[1] * g[1] + r[2] * g[2];
    [row(&t[0]), row(&t[1]), row(&t[2])]
}

/// Uncondensed local FER for the combination (`Member3D._fer_unc`).
pub(crate) fn fer_unc(loads: &MemberLoads, geom: &MemberGeom, combo: &Combo) -> Result<V12, StructError> {
    let l = geom.len;
    let mut fer = [0.0; 12];
    for (case, &factor) in &combo.factors {
        for pl in loads.point.iter().filter(|p| &p.case == case) {
            check_point("a member", pl.x, l)?;
            let (p, x) = (factor * pl.p, pl.x);
            let unit = |i: usize| {
                let mut u = [0.0; 3];
                u[i] = p;
                to_local(&geom.t, u)
            };
            match pl.dir {
                LoadDir::Fx => add(&mut fer, fer_axial_pt(p, x, l)),
                LoadDir::Fy => add(&mut fer, fer_pt_load(p, x, l, false)),
                LoadDir::Fz => add(&mut fer, fer_pt_load(p, x, l, true)),
                LoadDir::Mx => add(&mut fer, fer_torque(p, x, l)),
                LoadDir::My => add(&mut fer, fer_moment(p, x, l, true)),
                LoadDir::Mz => add(&mut fer, fer_moment(p, x, l, false)),
                LoadDir::FX | LoadDir::FY | LoadDir::FZ => {
                    let f = unit(match pl.dir {
                        LoadDir::FX => 0,
                        LoadDir::FY => 1,
                        _ => 2,
                    });
                    add(&mut fer, fer_axial_pt(f[0], x, l));
                    add(&mut fer, fer_pt_load(f[1], x, l, false));
                    add(&mut fer, fer_pt_load(f[2], x, l, true));
                }
                LoadDir::MX | LoadDir::MY | LoadDir::MZ => {
                    let f = unit(match pl.dir {
                        LoadDir::MX => 0,
                        LoadDir::MY => 1,
                        _ => 2,
                    });
                    add(&mut fer, fer_torque(f[0], x, l));
                    add(&mut fer, fer_moment(f[1], x, l, true));
                    add(&mut fer, fer_moment(f[2], x, l, false));
                }
            }
        }
        for dl in loads.dist.iter().filter(|d| &d.case == case) {
            let (x1, x2) = (dl.x1.unwrap_or(0.0), dl.x2.unwrap_or(l));
            check_span("a member", dl.dir, x1, x2, l)?;
            let (w1, w2) = (factor * dl.w1, factor * dl.w2);
            match dl.dir {
                LoadDir::Fx => add(&mut fer, fer_axial_lin(w1, w2, x1, x2, l)),
                LoadDir::Fy => add(&mut fer, fer_lin_load(w1, w2, x1, x2, l, false)),
                LoadDir::Fz => add(&mut fer, fer_lin_load(w1, w2, x1, x2, l, true)),
                _ => {
                    let i = match dl.dir {
                        LoadDir::FX => 0,
                        LoadDir::FY => 1,
                        _ => 2,
                    };
                    let (mut u1, mut u2) = ([0.0; 3], [0.0; 3]);
                    u1[i] = w1;
                    u2[i] = w2;
                    let (a, b) = (to_local(&geom.t, u1), to_local(&geom.t, u2));
                    add(&mut fer, fer_axial_lin(a[0], b[0], x1, x2, l));
                    add(&mut fer, fer_lin_load(a[1], b[1], x1, x2, l, false));
                    add(&mut fer, fer_lin_load(a[2], b[2], x1, x2, l, true));
                }
            }
        }
    }
    if fer.iter().any(|x| !x.is_finite()) {
        return invalid("member loads produce a non-finite fixed-end reaction".into());
    }
    Ok(fer)
}

/// Local fixed-end reactions, condensed for the releases (`Member3D.fer`).
pub(crate) fn member_fer(loads: &MemberLoads, geom: &MemberGeom, releases: &[bool; 12], combo: &Combo) -> Result<[f64; 12], StructError> {
    let fer = fer_unc(loads, geom, combo)?;
    let rel: Vec<usize> = (0..12).filter(|i| releases[*i]).collect();
    if rel.is_empty() {
        return Ok(fer);
    }
    let free: Vec<usize> = (0..12).filter(|i| !releases[*i]).collect();
    // k12 k22^-1 only needs the stiffness pattern: each block (axial, torsion, bending y, bending z)
    // scales as one property, which cancels, so unit properties give the same result as the real ones.
    let k = crate::member::local_k(1.0, 1.0, &Section { a: 1.0, iy: 1.0, iz: 1.0, j: 1.0, zy: None, zz: None }, geom.len, &[false; 12]);
    let mut k22: Vec<Vec<f64>> = rel.iter().map(|r| rel.iter().map(|c| k[*r][*c]).collect()).collect();
    let mut x: Vec<Vec<f64>> = rel.iter().map(|r| vec![fer[*r]]).collect();
    solve(&mut k22, &mut x);
    let mut out = [0.0; 12];
    for r in &free {
        let corr: f64 = rel.iter().zip(&x).map(|(q, xq)| k[*r][*q] * xq[0]).sum();
        out[*r] = fer[*r] - corr;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::member::{Element, MemberFer, TwoNode};
    use std::collections::BTreeMap;

    const L: f64 = 1000.0;

    fn combo() -> Combo {
        Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), 1.0)]), tags: vec![] }
    }
    fn geom() -> MemberGeom {
        MemberGeom { len: L, t: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] }
    }
    fn pt(dir: LoadDir, p: f64, x: f64) -> MemberPointLoad {
        MemberPointLoad { member: "M".into(), dir, p, x, case: DEFAULT_CASE.into() }
    }
    fn dl(dir: LoadDir, w1: f64, w2: f64, x1: f64, x2: f64) -> MemberDistLoad {
        MemberDistLoad { member: "M".into(), dir, w1, w2, x1: Some(x1), x2: Some(x2), case: DEFAULT_CASE.into() }
    }
    fn near(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-9 * b.abs().max(1e-9) + 1e-12, "{a} vs {b}");
    }
    fn fer(loads: &MemberLoads, g: &MemberGeom) -> [f64; 12] {
        member_fer(loads, g, &[false; 12], &combo()).unwrap()
    }
    fn model(len: f64) -> Model {
        let mut m = Model::default();
        m.nodes.insert("a".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
        m.nodes.insert("b".into(), Node { x: len, y: 0.0, z: 0.0 });
        m.materials.insert("m".into(), Material { e: 2e5, g: 8e4, nu: 0.3, weight_density: 7.698e-5, fy: None });
        m.sections.insert("s".into(), Section { a: 119.63, iy: 3000.0, iz: 8508.8, j: 100.0, zy: None, zz: None });
        m.members.insert(
            "M".into(),
            Member {
                i: "a".into(),
                j: "b".into(),
                material: "m".into(),
                section: "s".into(),
                rotation_deg: 0.0,
                local_y: None,
                releases: [false; 12],
                kind: Behaviour::Both,
                offset_i: [0.0; 3],
                offset_j: [0.0; 3],
            },
        );
        m
    }

    #[test]
    fn point_load_mid_fixed_fixed() {
        let p = 1000.0;
        let f = fer(&MemberLoads { point: vec![pt(LoadDir::Fy, p, L / 2.0)], dist: vec![], len: L }, &geom());
        near(f[1], -p / 2.0);
        near(f[7], -p / 2.0);
        near(f[5], -p * L / 8.0);
        near(f[11], p * L / 8.0);
    }

    #[test]
    fn udl_fixed_fixed() {
        let w = 2.0;
        let f = fer(&MemberLoads { point: vec![], dist: vec![dl(LoadDir::Fy, w, w, 0.0, L)], len: L }, &geom());
        near(f[1], -w * L / 2.0);
        near(f[7], -w * L / 2.0);
        near(f[5], -w * L * L / 12.0);
        near(f[11], w * L * L / 12.0);
    }

    #[test]
    fn trapezoidal_partial() {
        // w goes 3 -> 8 over [200, 700]. Every FER term is -integral of w(x) N_k(x) with the Hermite shapes
        // N1 = 1-3s^2+2s^3, N2 = L(s-2s^2+s^3), N3 = 3s^2-2s^3, N4 = L(s^3-s^2), s = x/L (Simpson, n = 4000).
        let (w1, w2, x1, x2) = (3.0, 8.0, 200.0, 700.0);
        let loads = MemberLoads { point: vec![], dist: vec![dl(LoadDir::Fy, w1, w2, x1, x2)], len: L };
        let f = fer(&loads, &geom());
        let n = 4000;
        let h = (x2 - x1) / n as f64;
        let mut want = [0.0; 4];
        for i in 0..=n {
            let x = x1 + h * i as f64;
            let c = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let w = w1 + (w2 - w1) * (x - x1) / (x2 - x1);
            let s = x / L;
            let nk = [1.0 - 3.0 * s * s + 2.0 * s.powi(3), L * (s - 2.0 * s * s + s.powi(3)), 3.0 * s * s - 2.0 * s.powi(3), L * (s.powi(3) - s * s)];
            for k in 0..4 {
                want[k] -= c * w * nk[k] * h / 3.0;
            }
        }
        for (idx, k) in [1, 5, 7, 11].into_iter().zip(0..4) {
            near(f[idx], want[k]);
        }
        // Fz mirrors Fy with the moment signs flipped.
        let fz = fer(&MemberLoads { point: vec![], dist: vec![dl(LoadDir::Fz, w1, w2, x1, x2)], len: L }, &geom());
        near(fz[2], f[1]);
        near(fz[4], -f[5]);
        near(fz[8], f[7]);
        near(fz[10], -f[11]);
    }

    #[test]
    fn global_load_on_sloped_member_projects() {
        let mut m = model(L);
        m.nodes.insert("b".into(), Node { x: 1000.0, y: 1000.0, z: 0.0 });
        let g = member_geom([0.0; 3], [1000.0, 1000.0, 0.0], &m.members["M"]).unwrap();
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let p = 500.0;
        let x = g.len / 3.0;
        let glob = MemberLoads { point: vec![pt(LoadDir::FY, -p, x)], dist: vec![], len: g.len };
        let local = MemberLoads { point: vec![pt(LoadDir::Fx, -p * s, x), pt(LoadDir::Fy, -p * s, x)], dist: vec![], len: g.len };
        let (a, b) = (fer(&glob, &g), fer(&local, &g));
        for i in 0..12 {
            near(a[i] + 1e-12, b[i] + 1e-12);
        }
        // Through the element: the global node forces sum to +P in Y (FER = minus the load).
        let el = TwoNode {
            nodes: [0, 1],
            k: [[0.0; 12]; 12],
            member: Some(MemberFer {
                loads: glob,
                geom: g.clone(),
                releases: [false; 12],
                offset_i: [0.0; 3],
                offset_j: [0.0; 3],
                kg_unit: [[0.0; 12]; 12],
            }),
        };
        let g2 = el.fer_global(&m, &combo()).unwrap();
        near(g2[1] + g2[7], p);
        assert!((g2[0] + g2[6]).abs() < 1e-9);
        // A distributed global load projects the same way.
        let gl = g.len;
        let gd = MemberLoads { point: vec![], dist: vec![dl(LoadDir::FY, -2.0, -2.0, 0.0, gl)], len: gl };
        let ld = MemberLoads {
            point: vec![],
            dist: vec![dl(LoadDir::Fx, -2.0 * s, -2.0 * s, 0.0, gl), dl(LoadDir::Fy, -2.0 * s, -2.0 * s, 0.0, gl)],
            len: gl,
        };
        let (a, b) = (fer(&gd, &g), fer(&ld, &g));
        for i in 0..12 {
            near(a[i] + 1e-9, b[i] + 1e-9);
        }
    }

    #[test]
    fn offset_adds_force_moment_to_node() {
        let mut m = model(L);
        let mem = m.members.get_mut("M").unwrap();
        mem.offset_i = [0.0, 0.0, 100.0];
        mem.offset_j = [0.0, 0.0, 100.0];
        let g = member_geom([0.0; 3], [L, 0.0, 0.0], &m.members["M"]).unwrap();
        let loads = MemberLoads { point: vec![pt(LoadDir::Fx, 10.0, 0.0)], dist: vec![], len: L };
        let el = TwoNode {
            nodes: [0, 1],
            k: [[0.0; 12]; 12],
            member: Some(MemberFer {
                loads,
                geom: g,
                releases: [false; 12],
                offset_i: [0.0, 0.0, 100.0],
                offset_j: [0.0, 0.0, 100.0],
                kg_unit: [[0.0; 12]; 12],
            }),
        };
        let f = el.fer_global(&m, &combo()).unwrap();
        // End force -10 along x at height 100: node moment o x F = (0, 100*-10, 0).
        near(f[0], -10.0);
        near(f[4], -1000.0);
    }

    #[test]
    fn self_weight_equals_wdensity_area() {
        let mut m = model(L);
        m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: -1.0, case: DEFAULT_CASE.into() });
        let loads = member_loads(&m, "M").unwrap();
        assert_eq!(loads.dist.len(), 1);
        let d = &loads.dist[0];
        assert_eq!((d.dir, d.x1, d.x2), (LoadDir::FY, Some(0.0), Some(L)));
        near(d.w1, -7.698e-5 * 119.63);
        near(d.w2, d.w1);
        assert!((d.w1 + 9.209e-3).abs() < 1e-6); // the brief's rounded figure
    }

    #[test]
    fn load_positions() {
        let check = |x: f64| {
            let mut m = model(L);
            m.member_point_loads.push(pt(LoadDir::Fy, 1.0, x));
            (m.validate(), member_loads(&m, "M").map(|_| ()))
        };
        for x in [0.0, L] {
            let (a, b) = check(x);
            assert!(a.is_ok() && b.is_ok(), "{x}");
        }
        for x in [-1.0, L + 1.0] {
            let (a, b) = check(x);
            for r in [a, b] {
                match r {
                    Err(StructError::Invalid { what }) => assert!(what.contains('M'), "{what}"),
                    other => panic!("{x}: {other:?}"),
                }
            }
        }
        for (x1, x2) in [(300.0, 300.0), (400.0, 300.0), (-1.0, 500.0), (0.0, L + 1.0)] {
            let mut m = model(L);
            m.member_dist_loads.push(dl(LoadDir::Fy, 1.0, 1.0, x1, x2));
            assert!(matches!(m.validate(), Err(StructError::Invalid { .. })), "{x1} {x2}");
            assert!(matches!(member_loads(&m, "M"), Err(StructError::Invalid { .. })));
        }
        let mut m = model(L);
        m.member_dist_loads.push(dl(LoadDir::Fy, 1.0, 1.0, 0.0, L));
        assert!(m.validate().is_ok());
        m.member_dist_loads.push(dl(LoadDir::Mz, 1.0, 1.0, 0.0, L));
        assert!(matches!(m.validate(), Err(StructError::Invalid { .. })));
        // Defaults resolve to 0 and L.
        let mut m = model(L);
        m.member_dist_loads.push(MemberDistLoad { x1: None, x2: None, ..dl(LoadDir::Fy, 1.0, 1.0, 0.0, 0.0) });
        let d = &member_loads(&m, "M").unwrap().dist[0];
        assert_eq!((d.x1, d.x2), (Some(0.0), Some(L)));
    }

    #[test]
    fn slice_rebases_and_clips() {
        let loads = MemberLoads {
            point: vec![pt(LoadDir::Fy, 1.0, 0.0), pt(LoadDir::Fy, 2.0, 400.0), pt(LoadDir::Fy, 3.0, L)],
            dist: vec![dl(LoadDir::Fy, 0.0, 10.0, 0.0, L)],
            len: L,
        };
        let (a, b) = (loads.slice(0.0, 400.0), loads.slice(400.0, L));
        assert_eq!(a.point.iter().map(|p| (p.p, p.x)).collect::<Vec<_>>(), [(1.0, 0.0)]);
        assert_eq!(b.point.iter().map(|p| (p.p, p.x)).collect::<Vec<_>>(), [(2.0, 0.0), (3.0, 600.0)]);
        let d = &b.dist[0];
        near(d.w1, 4.0);
        near(d.w2, 10.0);
        assert_eq!((d.x1, d.x2), (Some(0.0), Some(600.0)));
        let total = |l: &MemberLoads| l.dist.iter().map(|d| (d.w1 + d.w2) / 2.0 * (d.x2.unwrap() - d.x1.unwrap())).sum::<f64>();
        near(total(&a) + total(&b), total(&loads));
    }

    #[test]
    fn release_condenses_fer() {
        // Propped cantilever: fixed at i, pinned (Rz released) at j, UDL w -> Fy_i = 5wL/8, M_i = wL^2/8.
        let w = 2.0;
        let mut r = [false; 12];
        r[11] = true;
        let loads = MemberLoads { point: vec![], dist: vec![dl(LoadDir::Fy, w, w, 0.0, L)], len: L };
        let f = member_fer(&loads, &geom(), &r, &combo()).unwrap();
        near(f[1], -5.0 * w * L / 8.0);
        near(f[7], -3.0 * w * L / 8.0);
        near(f[5], -w * L * L / 8.0);
        assert_eq!(f[11], 0.0);
    }
}
