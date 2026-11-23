//! A mathematically continuous beam segment, adapted from PyNite `BeamSegZ.py`, `BeamSegY.py` and
//! `Member3D.py` (`_segment_member`); MIT, see the notice in `lib.rs`, with their P-little-delta
//! branches for a P-Delta solve (`p_delta`).
//!
//! One type serves both: `Plane::Z` is PyNite's `BeamSegZ` (bending about local z, deflection in
//! local y), `Plane::Y` its `BeamSegY` (bending about local y, deflection in local z). The two only
//! differ in the signs of the moment, slope and deflection formulas, as in PyNite.

use crate::fer::MemberLoads;
use crate::model::{Combo, LoadDir, Section};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Plane {
    Z,
    Y,
}

/// Python's `round(x, 10)`, used by PyNite for every position comparison.
pub(crate) fn r10(x: f64) -> f64 {
    (x * 1e10).round() / 1e10
}

#[derive(Clone, Debug)]
pub(crate) struct BeamSeg {
    pub plane: Plane,
    pub x1: f64,
    pub x2: f64,
    pub w1: f64,
    pub w2: f64,
    pub p1: f64,
    pub p2: f64,
    pub v1: f64,
    pub m1: f64,
    /// PyNite's `P1`: axial force at the start (positive in compression).
    pub n1: f64,
    pub t1: f64,
    pub theta1: f64,
    pub delta1: f64,
    pub delta_x1: f64,
    pub ei: f64,
    pub ea: f64,
    /// After a P-Delta solve: the moment, slope and deflection include P-little-delta.
    pub p_delta: bool,
}

impl BeamSeg {
    pub(crate) fn new(plane: Plane, x1: f64, x2: f64, ei: f64, ea: f64) -> Self {
        BeamSeg {
            plane,
            x1,
            x2,
            w1: 0.0,
            w2: 0.0,
            p1: 0.0,
            p2: 0.0,
            v1: 0.0,
            m1: 0.0,
            n1: 0.0,
            t1: 0.0,
            theta1: 0.0,
            delta1: 0.0,
            delta_x1: 0.0,
            ei,
            ea,
            p_delta: false,
        }
    }

    pub(crate) fn length(&self) -> f64 {
        self.x2 - self.x1
    }

    pub(crate) fn shear(&self, x: f64) -> f64 {
        self.v1 + self.w1 * x + x * x * (self.w2 - self.w1) / (2.0 * self.length())
    }

    pub(crate) fn moment(&self, x: f64) -> f64 {
        let m1 = if self.plane == Plane::Z { self.m1 } else { -self.m1 };
        let m = m1 - self.v1 * x - self.w1 * x * x / 2.0 - x.powi(3) * (self.w2 - self.w1) / (6.0 * self.length());
        if self.p_delta { m + self.n1 * (self.deflection(x) - self.delta1) } else { m }
    }

    pub(crate) fn axial(&self, x: f64) -> f64 {
        self.n1 + (self.p2 - self.p1) / (2.0 * self.length()) * x * x + self.p1 * x
    }

    pub(crate) fn slope(&self, x: f64) -> f64 {
        let (v1, w1, w2, l, ei) = (self.v1, self.w1, self.w2, self.length(), self.ei);
        let quartic = x.powi(4) * (w1 - w2) / (24.0 * l);
        // P-little-delta adds P1 (delta_x - delta_1) to the moment term.
        let pd = if self.p_delta { self.n1 * (self.deflection(x) - self.delta1) } else { 0.0 };
        match self.plane {
            Plane::Z => self.theta1 - (-v1 * x * x / 2.0 - w1 * x.powi(3) / 6.0 + x * (self.m1 + pd) + quartic) / ei,
            Plane::Y => self.theta1 + (-v1 * x * x / 2.0 - w1 * x.powi(3) / 6.0 + x * (-self.m1 + pd) + quartic) / ei,
        }
    }

    pub(crate) fn deflection(&self, x: f64) -> f64 {
        let (v1, w1, w2, l, ei) = (self.v1, self.w1, self.w2, self.length(), self.ei);
        let common = self.delta1 + v1 * x.powi(3) / (6.0 * ei) + w1 * x.powi(4) / (24.0 * ei) + x.powi(5) * (w2 - w1) / (120.0 * ei * l);
        let linear = match self.plane {
            Plane::Z => common + self.theta1 * x - x * x * self.m1 / (2.0 * ei),
            Plane::Y => common - self.theta1 * x + x * x * self.m1 / (2.0 * ei),
        };
        if !self.p_delta {
            return linear;
        }
        // PyNite's P-delta form for both planes: (linear + P1 delta_1 x^2 / 2EI) / (1 + P1 x^2 / 2EI).
        let a = self.n1 * x * x / (2.0 * ei);
        (linear + a * self.delta1) / (1.0 + a)
    }

    pub(crate) fn axial_deflection(&self, x: f64) -> f64 {
        let (p1, p2, l) = (self.p1, self.p2, self.length());
        self.delta_x1 - (self.n1 * x + p1 * x * x / 2.0 + (p2 - p1) * x.powi(3) / (6.0 * l)) / self.ea
    }

    /// PyNite's candidate list `[x1, 0, L]`: the zero of the linear term, if it lies on the segment.
    fn shear_points(&self) -> [f64; 3] {
        let l = self.length();
        let x1 = if self.w1 - self.w2 == 0.0 { 0.0 } else { self.w1 * l / (self.w1 - self.w2) };
        [if r10(x1) < 0.0 || r10(x1) > r10(l) { 0.0 } else { x1 }, 0.0, l]
    }

    pub(crate) fn shear_range(&self) -> (f64, f64) {
        range(self.shear_points().map(|x| self.shear(x)))
    }

    /// PyNite's `max_moment`/`min_moment` candidates: the roots of the shear quadratic and the ends.
    pub(crate) fn moment_range(&self) -> (f64, f64) {
        let l = self.length();
        let (a, b, c) = (-(self.w2 - self.w1) / (2.0 * l), -self.w1, -self.v1);
        let (mut x1, mut x2) = (0.0, 0.0);
        if a == 0.0 {
            if b != 0.0 {
                x1 = -c / b;
            }
        } else if b * b - 4.0 * a * c >= 0.0 {
            let s = (b * b - 4.0 * a * c).sqrt();
            x1 = (-b + s) / (2.0 * a);
            x2 = (-b - s) / (2.0 * a);
        }
        let on = |x: f64| if r10(x) < 0.0 || r10(x) > r10(l) { 0.0 } else { x };
        range([on(x1), on(x2), 0.0, l].map(|x| self.moment(x)))
    }

    pub(crate) fn axial_range(&self) -> (f64, f64) {
        let l = self.length();
        let x1 = if self.p1 - self.p2 != 0.0 { l * self.p1 / (self.p1 - self.p2) } else { 0.0 };
        let x1 = if r10(x1) < 0.0 || r10(x1) > r10(l) { 0.0 } else { x1 };
        range([x1, 0.0, l].map(|x| self.axial(x)))
    }
}

fn range<const N: usize>(v: [f64; N]) -> (f64, f64) {
    v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(*x), hi.max(*x)))
}

/// Everything `_segment_member` needs about one sub-member, all in its local axes.
pub(crate) struct SubInput<'a> {
    pub len: f64,
    /// Rows = local x, y, z in global axes.
    pub t: &'a [[f64; 3]; 3],
    pub loads: &'a MemberLoads,
    pub combo: &'a Combo,
    /// Local end forces `k d + fer` (condensed).
    pub f: &'a [f64; 12],
    /// Uncondensed local fixed-end reactions.
    pub fer: &'a [f64; 12],
    /// Local end displacements.
    pub d: &'a [f64; 12],
    pub e: f64,
    pub section: &'a Section,
    /// The combination was solved with P-Delta: bending segments include P-little-delta.
    pub p_delta: bool,
}

/// The segments of one sub-member: bending about z (`z`), about y (`y`), and torsion (`x`).
pub(crate) struct Segments {
    pub z: Vec<BeamSeg>,
    pub y: Vec<BeamSeg>,
    pub x: Vec<BeamSeg>,
}

fn to_local(t: &[[f64; 3]; 3], g: [f64; 3]) -> [f64; 3] {
    let row = |r: &[f64; 3]| r[0] * g[0] + r[1] * g[1] + r[2] * g[2];
    [row(&t[0]), row(&t[1]), row(&t[2])]
}

/// Adapted from `Member3D._segment_member`: split at the member ends and every load discontinuity,
/// seed the first segment from the end forces and the slope-deflection start slope, then carry
/// slope, deflection and axial deflection from each segment to the next.
pub(crate) fn segment_member(inp: &SubInput) -> Segments {
    let l = inp.len;
    let (e, a, iy, iz) = (inp.e, inp.section.a, inp.section.iy, inp.section.iz);
    let mut disconts = vec![0.0, l];
    disconts.extend(inp.loads.point.iter().map(|p| p.x));
    for dl in &inp.loads.dist {
        disconts.push(dl.x1.unwrap_or(0.0));
        disconts.push(dl.x2.unwrap_or(l));
    }
    disconts.retain(|x| x.is_finite());
    disconts.sort_by(f64::total_cmp);
    // PyNite keeps exact duplicates only once; values closer than rounding noise would make a
    // zero-length segment (a division by zero), so those collapse too.
    let tol = 1e-12 * l.max(1.0);
    let mut cuts: Vec<f64> = Vec::new();
    for x in disconts {
        if x < 0.0 || x > l || cuts.last().is_some_and(|p| x - p <= tol) {
            continue;
        }
        cuts.push(x);
    }
    if let Some(last) = cuts.last_mut() {
        *last = l;
    }
    let n = cuts.len().saturating_sub(1);
    let mut z = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    let mut xs = Vec::with_capacity(n);
    for w in cuts.windows(2) {
        let &[x1, x2] = w else { continue };
        z.push(BeamSeg { p_delta: inp.p_delta, ..BeamSeg::new(Plane::Z, x1, x2, e * iz, e * a) });
        y.push(BeamSeg { p_delta: inp.p_delta, ..BeamSeg::new(Plane::Y, x1, x2, e * iy, e * a) });
        xs.push(BeamSeg::new(Plane::Z, x1, x2, 0.0, e * a));
    }

    let (f, fer, d) = (inp.f, inp.fer, inp.d);
    // Slope at the start by slope-deflection (releases may hide it from the displacement vector);
    // the moments about local y use the opposite sign convention there, as in PyNite.
    let (m1z, m2z, m1y, m2y) = (f[5], f[11], -f[4], -f[10]);
    let (fem1z, fem2z, fem1y, fem2y) = (fer[5], fer[11], -fer[4], -fer[10]);
    if let (Some(sz), Some(sy), Some(sx)) = (z.first_mut(), y.first_mut(), xs.first_mut()) {
        sz.delta1 = d[1];
        sy.delta1 = d[2];
        sz.theta1 = 1.0 / 3.0 * ((m1z - fem1z) * l / (e * iz) - (m2z - fem2z) * l / (2.0 * e * iz) + 3.0 * (d[7] - d[1]) / l);
        sy.theta1 = -1.0 / 3.0 * ((m1y - fem1y) * l / (e * iy) - (m2y - fem2y) * l / (2.0 * e * iy) + 3.0 * (d[8] - d[2]) / l);
        sz.delta_x1 = d[0];
        sy.delta_x1 = d[0];
        sx.delta_x1 = d[0];
    }
    for i in 0..n {
        if let Some(k) = i.checked_sub(1)
            && let (Some(pz), Some(py), Some(px)) = (z.get(k), y.get(k), xs.get(k))
        {
            let zs = (pz.slope(pz.length()), pz.deflection(pz.length()), pz.axial_deflection(pz.length()));
            let ys = (py.slope(py.length()), py.deflection(py.length()), py.axial_deflection(py.length()));
            let xx = px.axial_deflection(px.length());
            if let (Some(sz), Some(sy), Some(sx)) = (z.get_mut(i), y.get_mut(i), xs.get_mut(i)) {
                (sz.theta1, sz.delta1, sz.delta_x1) = zs;
                (sy.theta1, sy.delta1, sy.delta_x1) = ys;
                sx.delta_x1 = xx;
            }
        }
        if let (Some(sz), Some(sy), Some(sx)) = (z.get_mut(i), y.get_mut(i), xs.get_mut(i)) {
            load_segment(inp, sz, sy, sx);
        }
    }
    Segments { z, y, x: xs }
}

/// The end forces and every load before or on the segment, as shear, moment, axial force and
/// torque at its start, plus the loads on it (`sum_load_effects`).
fn load_segment(inp: &SubInput, sz: &mut BeamSeg, sy: &mut BeamSeg, sx: &mut BeamSeg) {
    let (f, x) = (inp.f, sz.x1);
    sz.n1 = f[0];
    sz.v1 = f[1];
    sz.m1 = f[5] - f[1] * x;
    sy.n1 = f[0];
    sy.v1 = f[2];
    sy.m1 = f[4] + f[2] * x;
    sx.t1 = f[3];
    for (case, &factor) in &inp.combo.factors {
        for pl in inp.loads.point.iter().filter(|p| &p.case == case) {
            if r10(pl.x) > r10(x) {
                continue;
            }
            let p = pl.p;
            let at = |i: usize| {
                let mut u = [0.0; 3];
                u[i] = p;
                to_local(inp.t, u)
            };
            let force = |s: &mut BeamSeg, sy: &mut BeamSeg, fv: [f64; 3]| {
                s.n1 += factor * fv[0];
                s.v1 += factor * fv[1];
                s.m1 -= factor * fv[1] * (x - pl.x);
                sy.v1 += factor * fv[2];
                sy.m1 += factor * fv[2] * (x - pl.x);
            };
            match pl.dir {
                LoadDir::Fx => sz.n1 += factor * p,
                LoadDir::Fy => force(sz, sy, [0.0, p, 0.0]),
                LoadDir::Fz => force(sz, sy, [0.0, 0.0, p]),
                LoadDir::Mx => sx.t1 += factor * p,
                LoadDir::My => sy.m1 += factor * p,
                LoadDir::Mz => sz.m1 += factor * p,
                LoadDir::FX => force(sz, sy, at(0)),
                LoadDir::FY => force(sz, sy, at(1)),
                LoadDir::FZ => force(sz, sy, at(2)),
                LoadDir::MX | LoadDir::MY | LoadDir::MZ => {
                    let m = at(match pl.dir {
                        LoadDir::MX => 0,
                        LoadDir::MY => 1,
                        _ => 2,
                    });
                    sx.t1 += factor * m[0];
                    sy.m1 += factor * m[1];
                    sz.m1 += factor * m[2];
                }
            }
        }
        for dl in inp.loads.dist.iter().filter(|dl| &dl.case == case) {
            let (x1, x2) = (dl.x1.unwrap_or(0.0), dl.x2.unwrap_or(inp.len));
            if r10(x1) > r10(x) || !(x2 > x1) {
                continue;
            }
            let (w1, w2) = (factor * dl.w1, factor * dl.w2);
            // Local components (axial, y, z) of the load at its two ends.
            let (c1, c2) = match dl.dir {
                LoadDir::Fx => ([w1, 0.0, 0.0], [w2, 0.0, 0.0]),
                LoadDir::Fy => ([0.0, w1, 0.0], [0.0, w2, 0.0]),
                LoadDir::Fz => ([0.0, 0.0, w1], [0.0, 0.0, w2]),
                _ => {
                    let i = match dl.dir {
                        LoadDir::FX => 0,
                        LoadDir::FY => 1,
                        _ => 2,
                    };
                    let (mut u1, mut u2) = ([0.0; 3], [0.0; 3]);
                    u1[i] = w1;
                    u2[i] = w2;
                    (to_local(inp.t, u1), to_local(inp.t, u2))
                }
            };
            for k in 0..3 {
                let (a1, a2) = (c1[k], c2[k]);
                let (mut a2e, mut x2e) = (a2, x2);
                let at = |xx: f64| (a2 - a1) / (x2 - x1) * (xx - x1) + a1;
                if r10(x2) > r10(x) {
                    match k {
                        0 => {
                            sz.p1 += at(x);
                            sz.p2 += at(sz.x2);
                            sy.p1 += at(x);
                            sy.p2 += at(sy.x2);
                        }
                        1 => {
                            sz.w1 += at(x);
                            sz.w2 += at(sz.x2);
                        }
                        _ => {
                            sy.w1 += at(x);
                            sy.w2 += at(sy.x2);
                        }
                    }
                    a2e = at(x);
                    x2e = x;
                }
                let area = (a1 + a2e) / 2.0 * (x2e - x1);
                let arm = (x1 - x2e) * (2.0 * a1 * x1 - 3.0 * a1 * x + a1 * x2e + a2e * x1 - 3.0 * a2e * x + 2.0 * a2e * x2e) / 6.0;
                match k {
                    0 => sz.n1 += area,
                    1 => {
                        sz.v1 += area;
                        sz.m1 -= arm;
                    }
                    _ => {
                        sy.v1 += area;
                        sy.m1 += arm;
                    }
                }
            }
        }
    }
}
