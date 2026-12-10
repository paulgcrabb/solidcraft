//! Closed-form checks of the linear analysis (formulas in each test). E = 210000 MPa, G = 81000 MPa,
//! round tube A = 119.63 mm², I = 8508.8 mm⁴, J = 2I, L = 1000 mm. PyNite's signs: global results,
//! member end forces local, `f = k d + fer` (the forces the nodes put on the member's ends).

use std::collections::BTreeMap;

use solidcraft_structure::*;

const E: f64 = 210000.0;
const G: f64 = 81000.0;
const A: f64 = 119.63;
const I: f64 = 8508.8;
const J: f64 = 2.0 * I;
const L: f64 = 1000.0;
const P: f64 = 1000.0;
const W: f64 = 2.0;
const RHO: f64 = 7.698e-5;

const FY: usize = 1;
const FZ: usize = 2;
const MX: usize = 3;
const MY: usize = 4;
const MZ: usize = 5;

fn base() -> Model {
    let mut m = Model::default();
    m.materials.insert("S".into(), Material { e: E, g: G, nu: 0.3, weight_density: RHO, fy: None });
    m.sections.insert("T".into(), Section { a: A, iy: I, iz: I, j: J, zy: None, zz: None });
    m
}

fn node(m: &mut Model, n: &str, x: f64, y: f64, z: f64) {
    m.nodes.insert(n.into(), Node { x, y, z });
}

fn member<'a>(m: &'a mut Model, name: &str, i: &str, j: &str) -> &'a mut Member {
    m.members.insert(
        name.into(),
        Member {
            i: i.into(),
            j: j.into(),
            material: "S".into(),
            section: "T".into(),
            rotation_deg: 0.0,
            local_y: None,
            releases: [false; 12],
            kind: Behaviour::Both,
            offset_i: [0.0; 3],
            offset_j: [0.0; 3],
        },
    );
    m.members.get_mut(name).unwrap()
}

fn hold(m: &mut Model, n: &str, dofs: [bool; 6]) {
    m.supports.insert(n.into(), dofs);
}

fn load(m: &mut Model, n: &str, dof: usize, p: f64) {
    m.node_loads.push(NodeLoad { node: n.into(), dof, p, case: DEFAULT_CASE.into() });
}

fn udl(m: &mut Model, member: &str, dir: LoadDir, w: f64) {
    m.member_dist_loads.push(MemberDistLoad { member: member.into(), dir, w1: w, w2: w, x1: None, x2: None, case: DEFAULT_CASE.into() });
}

fn solve_with(m: &Model, s: &Settings) -> ComboResults {
    let r = analyze(m, s).unwrap();
    match r.combos.get("Combo 1") {
        Some(ComboOutcome::Solved(c)) => c.clone(),
        other => panic!("{other:?}"),
    }
}

fn solve(m: &Model) -> ComboResults {
    solve_with(m, &Settings::default())
}

/// 1e-6 relative, absolute floor `1e-9 · scale`.
fn close(got: f64, want: f64, scale: f64) {
    assert!((got - want).abs() <= 1e-6 * want.abs() + 1e-9 * scale, "got {got}, want {want}");
}

fn d(r: &ComboResults, n: &str, dof: usize) -> f64 {
    r.displacements[n][dof]
}

fn rx(r: &ComboResults, n: &str, dof: usize) -> f64 {
    r.reactions[n][dof]
}

/// N1 (0,0,0) fixed, N2 (L,0,0); one member along X (local axes = global).
fn cantilever() -> Model {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N2");
    hold(&mut m, "N1", [true; 6]);
    m
}

/// N1 (0), N2 (`a`), N3 (L) on one physical member N1-N3 that N2 splits.
fn span(a: f64, i_end: [bool; 6], j_end: [bool; 6]) -> Model {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", a, 0.0, 0.0);
    node(&mut m, "N3", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N3");
    hold(&mut m, "N1", i_end);
    hold(&mut m, "N3", j_end);
    m
}

const PIN: [bool; 6] = [true, true, true, true, false, false];
const ROLLER: [bool; 6] = [false, true, true, false, false, false];

fn m_cantilever_end_load() -> Model {
    let mut m = cantilever();
    load(&mut m, "N2", FY, -P);
    m
}

fn m_cantilever_udl() -> Model {
    let mut m = cantilever();
    udl(&mut m, "M1", LoadDir::Fy, -W);
    m
}

fn m_cantilever_end_torque() -> Model {
    let mut m = cantilever();
    load(&mut m, "N2", MX, P);
    m
}

fn m_simply_supported_mid_load() -> Model {
    let mut m = span(L / 2.0, PIN, ROLLER);
    // A member point load at the split node goes to the second sub-member at its start.
    m.member_point_loads.push(MemberPointLoad { member: "M1".into(), dir: LoadDir::Fy, p: -P, x: L / 2.0, case: DEFAULT_CASE.into() });
    m
}

fn m_simply_supported_off_centre() -> Model {
    let mut m = span(300.0, PIN, ROLLER);
    load(&mut m, "N2", FY, -P);
    m
}

fn m_simply_supported_udl() -> Model {
    let mut m = span(L / 2.0, PIN, ROLLER);
    udl(&mut m, "M1", LoadDir::Fy, -W);
    m
}

fn m_fixed_fixed_udl() -> Model {
    let mut m = span(L / 2.0, [true; 6], [true; 6]);
    udl(&mut m, "M1", LoadDir::Fy, -W);
    m
}

fn m_settled_fixed_fixed() -> Model {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N3", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N3");
    hold(&mut m, "N1", [true; 6]);
    // DY is not listed as supported: the enforced displacement alone makes it known (R9).
    hold(&mut m, "N3", [true, false, true, true, true, true]);
    m.enforced.push(Enforced { node: "N3".into(), dof: FY, value: -2.0 });
    m
}

fn m_release_makes_simple_span() -> Model {
    // Fixed at N1 but the member's Rz is released there, propped at N3: a simple span in XY.
    let mut m = span(L / 2.0, [true; 6], ROLLER);
    m.members.get_mut("M1").unwrap().releases[5] = true;
    udl(&mut m, "M1", LoadDir::Fy, -W);
    m
}

const K_SPRING: f64 = 10.0;

fn m_beam_on_spring() -> Model {
    let mut m = cantilever();
    m.support_springs.push(SupportSpring { node: "N2".into(), dof: FY, k: K_SPRING, direction: SpringDirection::Both });
    load(&mut m, "N2", FY, -P);
    m
}

/// Support node N1 at (0,0,-100); `offset_i = [0,0,100]` puts the member's start at the origin, so
/// the flexible member runs along X from (0,0,0) to N2 (L,0,0).
fn m_rigid_offset(dof: usize, p: f64) -> Model {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, -100.0);
    node(&mut m, "N2", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N2").offset_i = [0.0, 0.0, 100.0];
    hold(&mut m, "N1", [true; 6]);
    load(&mut m, "N2", dof, p);
    m
}

/// Collinear rigid arm: N1 (0,0,0) fixed, N2 (1000,0,0), `offset_i = [100,0,0]`, so the flexible
/// member runs from x = 100 to N2 (Lf = 900). E = 200000, I = 1e4 (EI = 2e9), UDL w = -2 along
/// local y over the flexible length.
fn m_collinear_arm() -> Model {
    let mut m = Model::default();
    m.materials.insert("S".into(), Material { e: 200000.0, g: 77000.0, nu: 0.3, weight_density: 0.0, fy: None });
    m.sections.insert("T".into(), Section { a: 100.0, iy: 1e4, iz: 1e4, j: 2e4, zy: None, zz: None });
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 1000.0, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N2").offset_i = [100.0, 0.0, 0.0];
    hold(&mut m, "N1", [true; 6]);
    udl(&mut m, "M1", LoadDir::Fy, -2.0);
    m
}

#[test]
fn collinear_rigid_arm_udl() {
    let m = m_collinear_arm();
    let r = solve(&m);
    // The arm is rigid and N1 is fixed, so the flexible part is a cantilever of Lf = 900 clamped at
    // x = 100: tip δ = w Lf⁴ / 8EI = 2 · 900⁴ / (8 · 2e9) = 6561e8 · 2 / 1.6e10 = 82.0125, down.
    close(d(&r, "N2", FY), -82.0125, 1.0);
    // Reactions: FY = w Lf = 1800; MZ balances the load's moment about N1, whose resultant 1800
    // acts at x = 100 + 450 = 550: (550,0,0) × (0,-1800,0) = (0,0,-990000), so MZ = +990000.
    close(rx(&r, "N1", FY), 1800.0, 1800.0);
    close(rx(&r, "N1", MZ), 990000.0, 990000.0);
    assert!(r.statics.relative < 1e-9, "{:?}", r.statics);
    // Positions are along the flexible length: the root moment (x = 0, at the arm's end) is
    // w Lf² / 2 = 810000, not the 990000 at the node; the tip carries none.
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = res.member("Combo 1", "M1").unwrap();
    close(v.length(), 900.0, 900.0);
    close(v.moment(Axis::Z, 0.0).abs(), 810000.0, 990000.0);
    close(v.moment(Axis::Z, 900.0), 0.0, 990000.0);
}

#[test]
fn perpendicular_rigid_arm_axial_udl_and_point_load() {
    // m_rigid_offset's geometry: N1 (0,0,-100) fixed, a 100 mm vertical arm, the flexible member
    // along X from (0,0,0) to N2 (L,0,0). Loads: axial UDL +1 N/mm along local x (total +1000 along
    // X at z = +100 above N1) and a point load of -50 along global Z at x = 500.
    let mut m = m_rigid_offset(0, 0.0);
    m.node_loads.clear();
    udl(&mut m, "M1", LoadDir::Fx, 1.0);
    m.member_point_loads.push(MemberPointLoad { member: "M1".into(), dir: LoadDir::FZ, p: -50.0, x: 500.0, case: DEFAULT_CASE.into() });
    let r = solve(&m);
    // Forces: FX = -1000, FZ = +50. Moments of the loads about N1 (r × F):
    //   axial resultant at (500,0,100): (500,0,100) × (1000,0,0) = (0, 100·1000, 0) = (0, 100000, 0);
    //   point load at (500,0,100):      (500,0,100) × (0,0,-50)   = (0, 500·50, 0)   = (0, 25000, 0).
    // The reaction moment balances them: MY = -125000.
    let want = [-1000.0, 0.0, 50.0, 0.0, -125000.0, 0.0];
    for (k, w) in want.iter().enumerate() {
        close(rx(&r, "N1", k), *w, 125000.0);
    }
    // The arm doesn't turn (N1 fixed, arm rigid), so the flexible part is a cantilever clamped at
    // x = 0: δ_tip = P a² (3L - a) / 6EI with P = 50 at a = 500, down; the tip stretches by w L² / 2EA.
    let a = 500.0;
    close(d(&r, "N2", FZ), -50.0 * a * a * (3.0 * L - a) / (6.0 * E * I), 1.0);
    close(d(&r, "N2", 0), 1.0 * L * L / (2.0 * E * A), 1.0);
    assert!(r.statics.relative < 1e-9, "{:?}", r.statics);
}

fn m_self_weight() -> Model {
    let mut m = cantilever();
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: -1.0, case: DEFAULT_CASE.into() });
    m
}

/// One member N1-N3 with N2 on it (split), against two members N1-N2, N2-N3.
fn m_split(two: bool) -> Model {
    let mut m = span(L / 2.0, [true; 6], ROLLER);
    load(&mut m, "N2", FY, -P);
    load(&mut m, "N2", FZ, 0.3 * P);
    if two {
        m.members.clear();
        member(&mut m, "Ma", "N1", "N2");
        member(&mut m, "Mb", "N2", "N3");
        udl(&mut m, "Ma", LoadDir::Fy, -W);
        udl(&mut m, "Mb", LoadDir::Fy, -W);
    } else {
        udl(&mut m, "M1", LoadDir::Fy, -W);
    }
    m
}

#[test]
fn cantilever_end_load() {
    let r = solve(&m_cantilever_end_load());
    // δ = PL³/3EI downward; root reaction P up and moment PL about +Z (balances (L,0,0)×(0,-P,0)).
    close(d(&r, "N2", FY), -P * L.powi(3) / (3.0 * E * I), 1.0);
    close(rx(&r, "N1", FY), P, P);
    close(rx(&r, "N1", MZ), P * L, P * L);
    // Member end forces (local = global here): the support pushes the i end up with P and turns it
    // with PL; the load pulls the j end down.
    let f = r.member_end_forces["M1"];
    close(f[1], P, P);
    close(f[5], P * L, P * L);
    close(f[7], -P, P);
    close(f[11], 0.0, P * L);
}

#[test]
fn cantilever_udl() {
    let r = solve(&m_cantilever_udl());
    // δ = wL⁴/8EI.
    close(d(&r, "N2", FY), -W * L.powi(4) / (8.0 * E * I), 1.0);
    close(rx(&r, "N1", FY), W * L, W * L);
    close(rx(&r, "N1", MZ), W * L * L / 2.0, W * L * L);
}

#[test]
fn cantilever_end_torque_round() {
    let r = solve(&m_cantilever_end_torque());
    // θ = TL/GJ.
    close(d(&r, "N2", MX), P * L / (G * J), 1.0);
    close(rx(&r, "N1", MX), -P, P);
}

#[test]
fn simply_supported_mid_load() {
    let r = solve(&m_simply_supported_mid_load());
    // δ = PL³/48EI.
    close(d(&r, "N2", FY), -P * L.powi(3) / (48.0 * E * I), 1.0);
    close(rx(&r, "N1", FY), P / 2.0, P);
    close(rx(&r, "N3", FY), P / 2.0, P);
}

#[test]
fn simply_supported_off_centre() {
    let r = solve(&m_simply_supported_off_centre());
    // δ under the load = Pa²b²/3EIL, a = 300, b = 700.
    let (a, b) = (300.0, 700.0);
    close(d(&r, "N2", FY), -P * a * a * b * b / (3.0 * E * I * L), 1.0);
    close(rx(&r, "N1", FY), P * b / L, P);
}

#[test]
fn simply_supported_udl() {
    let r = solve(&m_simply_supported_udl());
    // δ = 5wL⁴/384EI.
    close(d(&r, "N2", FY), -5.0 * W * L.powi(4) / (384.0 * E * I), 1.0);
}

#[test]
fn fixed_fixed_udl() {
    let r = solve(&m_fixed_fixed_udl());
    // δ = wL⁴/384EI; end moments wL²/12, +Z at the left end, -Z at the right.
    close(d(&r, "N2", FY), -W * L.powi(4) / (384.0 * E * I), 1.0);
    close(rx(&r, "N1", MZ), W * L * L / 12.0, W * L * L);
    close(rx(&r, "N3", MZ), -W * L * L / 12.0, W * L * L);
}

#[test]
fn settled_fixed_fixed() {
    let r = solve(&m_settled_fixed_fixed());
    // Right end settles δ = 2 down. v(x) = -δ(3s² - 2s³): shear 12EIδ/L³ (the right support pulls
    // down, the left one pushes up), end moments 6EIδ/L², both +Z (M1 + M3 = -L·R3y).
    let delta = 2.0;
    close(d(&r, "N3", FY), -delta, 1.0);
    let m = 6.0 * E * I * delta / (L * L);
    close(rx(&r, "N1", MZ), m, m);
    close(rx(&r, "N3", MZ), m, m);
    close(rx(&r, "N3", FY), -12.0 * E * I * delta / L.powi(3), m / L);
}

#[test]
fn release_makes_simple_span() {
    let m = m_release_makes_simple_span();
    let r = solve(&m);
    // Simple span: mid moment wL²/8 (sagging: negative in PyNite's sign), δ = 5wL⁴/384EI, no
    // moment at the released end. N2 splits the member at mid: the moment is continuous there.
    let mid = W * L * L / 8.0;
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    close(v.moment(Axis::Z, L / 2.0), -mid, mid);
    close(v.moment(Axis::Z, L / 2.0 - 1e-9), -mid, mid);
    close(v.moment(Axis::Z, 0.0), 0.0, mid);
    close(rx(&r, "N1", MZ), 0.0, mid);
    close(d(&r, "N2", FY), -5.0 * W * L.powi(4) / (384.0 * E * I), 1.0);
}

#[test]
fn beam_on_spring() {
    let r = solve(&m_beam_on_spring());
    // δ = P/(k + 3EI/L³); the spring's reaction is -k·D.
    let delta = P / (K_SPRING + 3.0 * E * I / L.powi(3));
    close(d(&r, "N2", FY), -delta, 1.0);
    close(rx(&r, "N2", FY), K_SPRING * delta, P);
    close(rx(&r, "N1", FY), P - K_SPRING * delta, P);
}

#[test]
fn rigid_offset_cantilever() {
    // (a) Load -Z along the vertical arm: the flexible cantilever bends as a plain one, δ = PL³/3EI.
    // Reaction moment about N1 balances r×F = (L,0,100)×(0,0,-P) = (0, PL, 0): MY = -PL.
    let r = solve(&m_rigid_offset(FZ, -P));
    close(d(&r, "N2", FZ), -P * L.powi(3) / (3.0 * E * I), 1.0);
    close(rx(&r, "N1", FZ), P, P);
    close(rx(&r, "N1", MY), -P * L, P * L);
    // (b) Axial tip load +X: the member carries only P, the arm carries P·100 to the support.
    // r×F = (L,0,100)×(P,0,0) = (0, 100P, 0), so the reaction moment about Y is -100P.
    let r = solve(&m_rigid_offset(0, P));
    close(d(&r, "N2", 0), P * L / (E * A), 1.0);
    close(rx(&r, "N1", 0), -P, P);
    close(rx(&r, "N1", MY), -100.0 * P, P * L);
    close(d(&r, "N2", FZ), 0.0, 1.0);
    // Axial force positive in compression: a tension member reads -P.
    close(r.member_end_forces["M1"][0], -P, P);
}

#[test]
fn self_weight_reactions() {
    let r = solve(&m_self_weight());
    // Σ reaction = weight_density·A·L.
    let total: f64 = r.reactions.values().map(|v| v[FY]).sum();
    close(total, RHO * A * L, RHO * A * L);
}

#[test]
fn node_on_member_splits_it() {
    let (one, two) = (solve(&m_split(false)), solve(&m_split(true)));
    for n in ["N1", "N2", "N3"] {
        for k in 0..6 {
            close(one.displacements[n][k], two.displacements[n][k], 1.0);
            if let Some(v) = one.reactions.get(n) {
                close(v[k], two.reactions[n][k], P * L);
            }
        }
    }
    let f = one.member_end_forces["M1"];
    let (fa, fb) = (two.member_end_forces["Ma"], two.member_end_forces["Mb"]);
    for k in 0..6 {
        close(f[k], fa[k], P * L);
        close(f[6 + k], fb[6 + k], P * L);
    }
    // Along the length, the split member reads as the two members it stands for.
    let (r1, r2) = (analyze(&m_split(false), &Settings::default()).unwrap(), analyze(&m_split(true), &Settings::default()).unwrap());
    let (v, va, vb) = (view(&r1, "M1"), view(&r2, "Ma"), view(&r2, "Mb"));
    for x in [0.0, 100.0, 250.0, 499.0, 500.0, 700.0, 1000.0] {
        let (w, xw) = if x < L / 2.0 { (&va, x) } else { (&vb, x - L / 2.0) };
        close(v.axial(x), w.axial(xw), P);
        for a in [Axis::Y, Axis::Z] {
            close(v.shear(a, x), w.shear(a, xw), P);
            close(v.moment(a, x), w.moment(a, xw), P * L);
            close(v.deflection(a, x), w.deflection(a, xw), 1.0);
        }
    }
}

#[test]
fn statics_balanced() {
    let models = [
        m_cantilever_end_load(),
        m_cantilever_udl(),
        m_cantilever_end_torque(),
        m_simply_supported_mid_load(),
        m_simply_supported_off_centre(),
        m_simply_supported_udl(),
        m_fixed_fixed_udl(),
        m_settled_fixed_fixed(),
        m_release_makes_simple_span(),
        m_beam_on_spring(),
        m_rigid_offset(FZ, -P),
        m_rigid_offset(0, P),
        m_self_weight(),
        m_split(false),
        m_split(true),
    ];
    for (i, m) in models.iter().enumerate() {
        let r = solve(m);
        assert!(r.statics.relative < 1e-9, "model {i}: {:?}", r.statics);
        let strict = solve_with(m, &Settings { statics_is_error: true, ..Settings::default() });
        assert_eq!(strict.displacements, r.displacements);
    }
}

#[test]
fn short_member_beside_long() {
    // N1 -2000- N2 -0.1- N3 -2000- N4, both ends fixed, load at N2. Never silent garbage: refused as
    // Unstable (the 0.1 mm piece's pivot is ~2.5e-13 of its diagonal; PyNite 3.2.1 also finds this
    // model singular), refused on statics when that is an error, or solved with a small residual.
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 2000.0, 0.0, 0.0);
    node(&mut m, "N3", 2000.1, 0.0, 0.0);
    node(&mut m, "N4", 4000.1, 0.0, 0.0);
    member(&mut m, "Ma", "N1", "N2");
    member(&mut m, "Mb", "N2", "N3");
    member(&mut m, "Mc", "N3", "N4");
    hold(&mut m, "N1", [true; 6]);
    hold(&mut m, "N4", [true; 6]);
    load(&mut m, "N2", FY, -P);
    // Nearly a fixed-fixed beam of 4000.1 with the load at a = 2000: δ = Pa³b³/(3EIL³).
    let (a, b, l): (f64, f64, f64) = (2000.0, 2000.1, 4000.1);
    let want = -P * a.powi(3) * b.powi(3) / (3.0 * E * I * l.powi(3));
    for strict in [false, true] {
        let r = analyze(&m, &Settings { statics_is_error: strict, ..Settings::default() }).unwrap();
        match &r.combos["Combo 1"] {
            ComboOutcome::Failed(StructError::Unstable { motions }) => {
                // R10b: the short member next to the moving nodes is named as the likelier cause.
                assert!(!motions.is_empty());
                for mo in motions {
                    assert!(mo.description.contains(" — or these members are too short to solve accurately: Mb (0.1 mm)"), "{mo:?}");
                }
            }
            ComboOutcome::Failed(StructError::Statics { combo, relative, .. }) if strict => {
                assert_eq!(combo, "Combo 1");
                assert!(*relative >= 1e-6);
            }
            ComboOutcome::Solved(c) => {
                if strict {
                    assert!(c.statics.relative < 1e-6, "{:?}", c.statics);
                }
                if c.statics.relative < 1e-6 {
                    assert!((c.displacements["N2"][FY] - want).abs() < 1e-4 * want.abs());
                }
            }
            other => panic!("strict {strict}: {other:?}"),
        }
    }
}

#[test]
fn statics_far_from_origin() {
    // The balanced UDL cantilever moved by (1e6, 1e6, 1e6). Moments about the bounding-box centre
    // keep the residual where it was; about the origin it grows by about distance / L_ref (~1e3).
    let shift = 1e6;
    let mut far = m_cantilever_udl();
    for n in far.nodes.values_mut() {
        n.x += shift;
        n.y += shift;
        n.z += shift;
    }
    let (near, far) = (solve(&m_cantilever_udl()), solve(&far));
    assert!(near.statics.relative < 1e-9, "{:?}", near.statics);
    assert!(far.statics.relative < 1e-9, "{:?}", far.statics);
    assert!(far.statics.relative <= 10.0 * near.statics.relative + 1e-15, "{:?} vs {:?}", far.statics, near.statics);
}

#[test]
fn stiff_spring_does_not_hide_soft_dof() {
    // A 2000 mm cantilever (tip lateral stiffness 3EI/L³ ≈ 0.67 N/mm) beside a separate, very stiff
    // axial spring. 1e11 is the stiffness that a pivot tolerance relative to the largest diagonal
    // would have turned the tip into a "free" DOF.
    let l: f64 = 2000.0;
    for k in [1e9, 1e11] {
        let mut m = base();
        node(&mut m, "N1", 0.0, 0.0, 0.0);
        node(&mut m, "N2", l, 0.0, 0.0);
        member(&mut m, "M1", "N1", "N2");
        hold(&mut m, "N1", [true; 6]);
        load(&mut m, "N2", FY, -P);
        node(&mut m, "S1", 0.0, 0.0, 500.0);
        node(&mut m, "S2", 100.0, 0.0, 500.0);
        m.springs.insert("K".into(), Spring { i: "S1".into(), j: "S2".into(), k, kind: Behaviour::Both });
        hold(&mut m, "S1", [true; 6]);
        hold(&mut m, "S2", [false, true, true, true, true, true]);
        load(&mut m, "S2", 0, P);
        let r = solve(&m);
        // δ = PL³/3EI; the spring lengthens by P/k (axial force -P: tension).
        close(d(&r, "N2", FY), -P * l.powi(3) / (3.0 * E * I), 1.0);
        close(d(&r, "S2", 0), P / k, P / k);
        close(r.spring_axial["K"], -P, P);
    }
}

#[test]
fn empty_combo_and_unused_case() {
    let mut m = m_cantilever_end_load();
    m.node_loads[0].case = "Lonely".into();
    m.combos.insert("C".into(), Combo { factors: BTreeMap::from([("Nothing".into(), 1.0)]), tags: vec![] });
    let r = analyze(&m, &Settings::default()).unwrap();
    assert_eq!(r.unused_cases, ["Lonely"]);
    assert_eq!(r.combos.keys().collect::<Vec<_>>(), ["C"]);
    let ComboOutcome::Solved(c) = &r.combos["C"] else { panic!("{:?}", r.combos["C"]) };
    // "Nothing" names no load entry: the combination is solved with no load, and says so.
    assert_eq!(c.missing_cases, ["Nothing"]);
    assert!(c.displacements.values().flatten().all(|v| *v == 0.0));
    assert!(c.reactions.values().flatten().all(|v| *v == 0.0));
    assert_eq!(c.statics.relative, 0.0);
}

#[test]
fn combo_tags_select_combos() {
    let mut m = m_cantilever_end_load();
    m.node_loads.push(NodeLoad { node: "N2".into(), dof: FZ, p: -P, case: "Wind".into() });
    m.combos.insert("Dead".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.5)]), tags: vec!["uls".into()] });
    m.combos.insert("Gust".into(), Combo { factors: BTreeMap::from([("Wind".into(), 1.0)]), tags: vec!["sls".into()] });
    let r = analyze(&m, &Settings { combo_tags: Some(vec!["uls".into()]), ..Settings::default() }).unwrap();
    assert_eq!(r.combos.keys().collect::<Vec<_>>(), ["Dead"]);
    assert_eq!(r.unused_cases, ["Wind"]);
    let ComboOutcome::Solved(c) = &r.combos["Dead"] else { panic!() };
    close(c.displacements["N2"][FY], -1.5 * P * L.powi(3) / (3.0 * E * I), 1.0);
}

/// Several combinations: each lists only the cases it names that no load entry uses, sorted.
#[test]
fn missing_cases_per_combination() {
    let mut m = m_cantilever_end_load();
    m.combos
        .insert("A".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.0), ("Snow".into(), 1.5), ("Ice".into(), 1.0)]), tags: vec![] });
    m.combos.insert("B".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.0)]), tags: vec![] });
    let r = analyze(&m, &Settings::default()).unwrap();
    assert_eq!(combo_of(&r, "A").missing_cases, ["Ice", "Snow"]);
    assert!(combo_of(&r, "B").missing_cases.is_empty());
}

#[test]
fn combo_tags_that_select_nothing_are_refused() {
    let mut m = m_cantilever_end_load();
    m.combos.insert("Dead".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.5)]), tags: vec!["uls".into()] });
    for tags in [vec!["typo".to_string()], vec![]] {
        match analyze(&m, &Settings { combo_tags: Some(tags.clone()), ..Settings::default() }) {
            Err(StructError::Invalid { what }) => assert!(what.contains("select no load combination"), "{what}"),
            other => panic!("{tags:?}: {other:?}"),
        }
    }
}

#[test]
fn overflowing_combo_fails_not_nan() {
    let mut m = cantilever();
    load(&mut m, "N2", FY, -1e10);
    m.combos.insert("Huge".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1e300)]), tags: vec![] });
    m.combos.insert("Plain".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.0)]), tags: vec![] });
    let r = analyze(&m, &Settings::default()).unwrap();
    match &r.combos["Huge"] {
        ComboOutcome::Failed(StructError::Invalid { what }) => assert!(what.contains("Huge") && what.contains("non-finite"), "{what}"),
        other => panic!("{other:?}"),
    }
    let ComboOutcome::Solved(c) = &r.combos["Plain"] else { panic!("{:?}", r.combos["Plain"]) };
    close(c.displacements["N2"][FY], -1e10 * L.powi(3) / (3.0 * E * I), 1.0);
}

#[test]
fn unsupported_frame_is_unstable_in_every_combo() {
    let mut m = m_cantilever_end_load();
    m.supports.clear();
    m.combos.insert("A".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 1.0)]), tags: vec![] });
    m.combos.insert("B".into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.into(), 2.0)]), tags: vec![] });
    let r = analyze(&m, &Settings::default()).unwrap();
    for name in ["A", "B"] {
        assert!(matches!(r.combos[name], ComboOutcome::Failed(StructError::Unstable { .. })), "{:?}", r.combos[name]);
    }
}

#[test]
fn coincident_nodes_on_a_member_are_refused() {
    let mut m = m_split(false);
    node(&mut m, "N2b", L / 2.0, 0.0, 0.0);
    assert!(matches!(analyze(&m, &Settings::default()), Err(StructError::Invalid { .. })));
}

// ---- member results along the length (PyNite signs: Mz is negative when the beam sags) ----

fn view<'a>(res: &'a Results, member: &str) -> MemberView<'a> {
    res.member("Combo 1", member).unwrap()
}

#[test]
fn ss_udl_moment_diagram() {
    let mut m = span(L / 3.0, PIN, ROLLER);
    udl(&mut m, "M1", LoadDir::Fy, -W);
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    assert_eq!(v.length(), L);
    let mid = W * L * L / 8.0;
    for i in 0..=10 {
        let x = L * i as f64 / 10.0;
        close(v.moment(Axis::Z, x), -W * x * (L - x) / 2.0, mid);
        close(v.shear(Axis::Y, x), W * (L / 2.0 - x), W * L);
    }
    // 5wL^4/384EI at mid span, and the arrays agree with the point functions.
    close(v.deflection(Axis::Y, L / 2.0), -5.0 * W * L.powi(4) / (384.0 * E * I), 1.0);
    // PyNite samples 100 points per sub-member, so the peak is only found to within the sampling.
    let peak = -5.0 * W * L.powi(4) / (384.0 * E * I);
    assert!(v.min_deflection(Axis::Y) <= peak * (1.0 - 1e-3) && v.min_deflection(Axis::Y) >= peak * (1.0 + 1e-3), "{}", v.min_deflection(Axis::Y));
    close(v.min_moment(Axis::Z), -mid, mid);
    close(v.max_moment(Axis::Z), 0.0, mid);
    let arr = v.moment_array(Axis::Z, 11);
    assert_eq!(arr.len(), 11);
    close(arr[5].0, L / 2.0, L);
    close(arr[5].1, -mid, mid);
    // Relative to each sub-member's own chord (PyNite): zero at the split node, and at the middle
    // of the second sub-member the deflection minus the chord through its two end deflections.
    let a = L / 3.0;
    assert!(v.rel_deflection(Axis::Y, a).abs() < 1e-9);
    let xm = (a + L) / 2.0;
    close(v.rel_deflection(Axis::Y, xm), v.deflection(Axis::Y, xm) - v.deflection(Axis::Y, a) / 2.0, 1.0);
}

#[test]
fn cantilever_deflection_curve() {
    let m = m_cantilever_end_load();
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    for i in 0..=10 {
        let x = L * i as f64 / 10.0;
        close(v.deflection(Axis::Y, x), -P * x * x * (3.0 * L - x) / (6.0 * E * I), 1.0);
        // Shear is constant; a cantilever hogs, which PyNite signs positive (Mz).
        close(v.shear(Axis::Y, x), P, P);
        close(v.moment(Axis::Z, x), P * (L - x), P * L);
    }
    close(v.min_deflection(Axis::Y), -P * L.powi(3) / (3.0 * E * I), 1.0);
    close(v.max_deflection(Axis::Y), 0.0, 1.0);
    close(v.deflection(Axis::Z, L), 0.0, 1.0);
}

#[test]
fn max_moment_finds_interior_peak() {
    let a = 300.0;
    let mut m = span(a, PIN, ROLLER);
    m.member_point_loads.push(MemberPointLoad { member: "M1".into(), dir: LoadDir::Fy, p: P, x: a, case: DEFAULT_CASE.into() });
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    let peak = P * a * (L - a) / L;
    close(v.max_moment(Axis::Z), peak, peak);
    close(v.moment(Axis::Z, a), peak, peak);
    close(v.min_moment(Axis::Z), 0.0, peak);
    // The shear jumps by P at the load.
    close(v.shear(Axis::Y, a + 1e-6) - v.shear(Axis::Y, a - 1e-6), P, P);
    close(v.max_shear(Axis::Y), P * a / L, P);
    close(v.min_shear(Axis::Y), -P * (L - a) / L, P);
}

#[test]
fn axial_positive_in_compression() {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 0.0, L, 0.0);
    member(&mut m, "M1", "N1", "N2");
    hold(&mut m, "N1", [true; 6]);
    load(&mut m, "N2", FY, -P);
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    for x in [0.0, L / 2.0, L] {
        close(v.axial(x), P, P);
    }
    close(v.max_axial(), P, P);
    close(v.min_axial(), P, P);
    // Shortening along local x: -PL/EA at the tip.
    close(v.deflection(Axis::X, L), -P * L / (E * A), 1e-3);
    // Pure axial: no shear, moment or torque.
    close(v.max_shear(Axis::Z), 0.0, P);
    close(v.max_torque(), 0.0, P);
}

#[test]
fn torque_is_constant_along_a_cantilever() {
    let m = m_cantilever_end_torque();
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    for x in [0.0, L / 2.0, L] {
        close(v.torque(x).abs(), P, P);
    }
    assert_eq!(v.max_torque(), v.min_torque());
}

#[test]
fn physical_member_spans_split() {
    let a = 400.0;
    let mut m = span(a, PIN, ROLLER);
    udl(&mut m, "M1", LoadDir::Fy, -W);
    m.member_point_loads.push(MemberPointLoad { member: "M1".into(), dir: LoadDir::Fz, p: 0.5 * P, x: 700.0, case: DEFAULT_CASE.into() });
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    let eps = 1e-7;
    for f in [
        |v: &MemberView, x: f64| v.moment(Axis::Z, x),
        |v: &MemberView, x: f64| v.shear(Axis::Y, x),
        |v: &MemberView, x: f64| v.deflection(Axis::Y, x),
        |v: &MemberView, x: f64| v.moment(Axis::Y, x),
        |v: &MemberView, x: f64| v.deflection(Axis::Z, x),
    ] {
        let (lo, hi) = (f(&v, a - eps), f(&v, a + eps));
        assert!((lo - hi).abs() <= 1e-6 * lo.abs().max(1.0), "{lo} vs {hi}");
    }
    // Out-of-plane point load at 700: the pin pushes back with P/2 * 300/1000 (shear = forces to the left).
    close(v.shear(Axis::Z, 0.0), -0.5 * P * 300.0 / L, P);
    close(v.deflection(Axis::Y, a), -W * a * (L.powi(3) - 2.0 * L * a * a + a.powi(3)) / (24.0 * E * I), 1.0);
}

/// Views read the model that was analysed (kept in the results), not the caller's copy: changing
/// or dropping the caller's model afterwards changes nothing.
#[test]
fn views_use_the_analysed_model() {
    let mut m = m_cantilever_udl();
    let res = analyze(&m, &Settings::default()).unwrap();
    let probe = |res: &Results| {
        let v = res.member("Combo 1", "M1").unwrap();
        (v.length(), v.moment(Axis::Z, 0.0), v.shear(Axis::Y, 300.0), v.deflection(Axis::Y, L))
    };
    let before = probe(&res);
    m.member_dist_loads[0].w1 = 100.0;
    m.nodes.get_mut("N2").unwrap().x = 5000.0;
    m.materials.get_mut("S").unwrap().e = 1.0;
    m.members.get_mut("M1").unwrap().offset_i = [10.0, 0.0, 0.0];
    assert_eq!(probe(&res), before);
    drop(m);
    assert_eq!(probe(&res), before);
    close(before.1.abs(), W * L * L / 2.0, W * L * L);
}

#[test]
fn hostile_arguments_never_panic() {
    let m = m_cantilever_end_load();
    let res = analyze(&m, &Settings::default()).unwrap();
    let v = view(&res, "M1");
    assert!(v.moment(Axis::Z, f64::NAN).is_nan());
    assert_eq!(v.moment(Axis::Z, -50.0), v.moment(Axis::Z, 0.0));
    assert_eq!(v.moment(Axis::Z, 5.0 * L), v.moment(Axis::Z, L));
    assert_eq!(v.moment(Axis::Z, f64::INFINITY), v.moment(Axis::Z, L));
    assert_eq!(v.axial_array(0).len(), 2);
    assert_eq!(v.moment_array(Axis::Z, usize::MAX).len(), 10_000);
    assert!(res.member("Nope", "M1").is_err());
    assert!(res.member("Combo 1", "Nope").is_err());
}

// ---- free motions (G5) and loose rotations (G5a) ----

fn unstable(m: &Model, s: &Settings) -> (Vec<FreeMotion>, String) {
    let r = analyze(m, s).unwrap();
    match &r.combos["Combo 1"] {
        ComboOutcome::Failed(e @ StructError::Unstable { motions }) => (motions.clone(), e.to_string()),
        other => panic!("{other:?}"),
    }
}

/// Portal frame in XZ: feet A (0,0,0) and D (L,0,0), top B (0,0,L) and C (L,0,L).
fn portal(feet: [bool; 6]) -> Model {
    let mut m = base();
    node(&mut m, "A", 0.0, 0.0, 0.0);
    node(&mut m, "B", 0.0, 0.0, L);
    node(&mut m, "C", L, 0.0, L);
    node(&mut m, "D", L, 0.0, 0.0);
    member(&mut m, "AB", "A", "B");
    member(&mut m, "BC", "B", "C");
    member(&mut m, "CD", "C", "D");
    hold(&mut m, "A", feet);
    hold(&mut m, "D", feet);
    m
}

#[test]
fn whole_frame_slides() {
    let (motions, text) = unstable(&portal([false, false, true, false, false, false]), &Settings::default());
    let all: String = motions.iter().map(|m| m.description.as_str()).collect::<Vec<_>>().join("; ");
    assert!(all.contains("slide along X") && all.contains("slide along Y"), "{all}");
    assert!(text.contains("slide along X") && text.contains("slide along Y"), "{text}");
    for mo in &motions {
        assert_eq!(mo.nodes, ["A", "B", "C", "D"], "{mo:?}");
    }
}

#[test]
fn whole_frame_spins() {
    let mut m = portal([false; 6]);
    m.supports.remove("D");
    hold(&mut m, "A", [true, true, true, false, false, false]);
    let (motions, _) = unstable(&m, &Settings::default());
    assert_eq!(motions.len(), 3);
    for mo in &motions {
        assert!(mo.description.starts_with("spin about "), "{mo:?}");
        assert_eq!(mo.nodes, ["A", "B", "C", "D"], "{mo:?}");
    }
}

#[test]
fn hinge_mechanism_lists_nodes() {
    // Planar four-bar A-B-C-D in XY, pinned joints, ground A and D fixed: B and C sway together.
    let mut m = base();
    node(&mut m, "A", 0.0, 0.0, 0.0);
    node(&mut m, "B", 0.0, L, 0.0);
    node(&mut m, "C", L, L, 0.0);
    node(&mut m, "D", L, 0.0, 0.0);
    for (name, i, j) in [("AB", "A", "B"), ("BC", "B", "C"), ("CD", "C", "D")] {
        let r = &mut member(&mut m, name, i, j).releases;
        for k in [4, 5, 10, 11] {
            r[k] = true;
        }
    }
    hold(&mut m, "A", [true; 6]);
    hold(&mut m, "D", [true; 6]);
    hold(&mut m, "B", [false, false, true, true, true, true]);
    hold(&mut m, "C", [false, false, true, true, true, true]);
    let (motions, _) = unstable(&m, &Settings::default());
    assert_eq!(motions.len(), 1, "{motions:?}");
    let mo = &motions[0];
    assert!(mo.description.starts_with("moves freely: "), "{mo:?}");
    assert!(mo.description.contains("B (DX)") && mo.description.contains("C (DX)"), "{mo:?}");
    assert_eq!(mo.nodes, ["B", "C"]);
}

#[test]
fn coincident_nodes_name_the_free_part() {
    // A-B is fixed at A; B2 sits on B but is a different node, so B2-C floats.
    let mut m = base();
    node(&mut m, "A", 0.0, 0.0, 0.0);
    node(&mut m, "B", L, 0.0, 0.0);
    node(&mut m, "B2", L, 0.0, 0.0);
    node(&mut m, "C", L, L, 0.0);
    member(&mut m, "M1", "A", "B");
    member(&mut m, "M2", "B2", "C");
    hold(&mut m, "A", [true; 6]);
    let (motions, _) = unstable(&m, &Settings::default());
    assert_eq!(motions.len(), 6, "{motions:?}");
    let mut named = std::collections::BTreeSet::new();
    for mo in &motions {
        assert!(!mo.nodes.iter().any(|n| n == "A" || n == "B"), "{mo:?}");
        named.extend(mo.nodes.iter().cloned());
    }
    assert_eq!(named.into_iter().collect::<Vec<_>>(), ["B2", "C"]);
}

#[test]
fn many_free_motions_are_counted() {
    let mut m = m_cantilever_end_load();
    m.supports.clear();
    node(&mut m, "N3", 0.0, L, 0.0);
    node(&mut m, "N4", L, L, 0.0);
    member(&mut m, "M2", "N3", "N4");
    let (motions, _) = unstable(&m, &Settings::default());
    assert_eq!(motions.len(), 7);
    assert_eq!(motions[6], FreeMotion { description: "and 6 more free motions".into(), nodes: vec![] });
}

/// Pin-jointed cantilever truss off a wall in XY (3-4-5 panels): A (0,0) and D (0,4000) pinned to the
/// wall, B (3000,0), C (3000,4000), tip E (6000,0) loaded with 10 kN down. Every member end releases
/// both bending moments; every node holds DZ.
fn wall_truss() -> Model {
    let mut m = base();
    for (n, x, y) in [("A", 0.0, 0.0), ("B", 3000.0, 0.0), ("C", 3000.0, 4000.0), ("D", 0.0, 4000.0), ("E", 6000.0, 0.0)] {
        node(&mut m, n, x, y, 0.0);
        hold(&mut m, n, [false, false, true, false, false, false]);
    }
    hold(&mut m, "A", [true, true, true, false, false, false]);
    hold(&mut m, "D", [true, true, true, false, false, false]);
    for (name, i, j) in [("AB", "A", "B"), ("BE", "B", "E"), ("DC", "D", "C"), ("CE", "C", "E"), ("BC", "B", "C"), ("DB", "D", "B")] {
        let r = &mut member(&mut m, name, i, j).releases;
        for k in [4, 5, 10, 11] {
            r[k] = true;
        }
    }
    load(&mut m, "E", FY, -10_000.0);
    m
}

#[test]
fn pin_jointed_truss_by_joints() {
    let m = wall_truss();
    // Without the hold, the pinned joints' rotations are free.
    assert!(!unstable(&m, &Settings::default()).0.is_empty());

    let on = Settings { hold_loose_rotations: true, ..Settings::default() };
    let res = analyze(&m, &on).unwrap();
    let ComboOutcome::Solved(c) = &res.combos["Combo 1"] else { panic!("{:?}", res.combos["Combo 1"]) };
    // Method of joints (tension +). E: T_CE·0.8 = 10000, T_BE = -0.6·T_CE. C: T_DC = 0.6·T_CE,
    // T_BC = -0.8·T_CE. B: T_DB·0.8 = -T_BC, T_AB = T_BE - 0.6·T_DB.
    let tension = [("CE", 12_500.0), ("BE", -7_500.0), ("DC", 7_500.0), ("BC", -10_000.0), ("DB", 12_500.0), ("AB", -15_000.0)];
    for (name, t) in tension {
        let v = view(&res, name);
        // Axial is positive in compression.
        close(v.axial(0.0), -t, 1e4);
        close(v.axial(v.length()), -t, 1e4);
        close(v.max_moment(Axis::Z).abs().max(v.min_moment(Axis::Z).abs()), 0.0, 1e4);
    }
    close(rx(c, "A", 0), 15_000.0, 1e4);
    close(rx(c, "D", 0), -15_000.0, 1e4);
    close(rx(c, "D", FY), 10_000.0, 1e4);
    // Held loose rotations carry nothing.
    let largest = c.reactions.values().flatten().fold(0.0_f64, |a, x| a.max(x.abs()));
    for (n, r) in &c.reactions {
        for m in &r[MX..=MZ] {
            assert!(m.abs() <= 1e-9 * largest, "{n}: {r:?}");
        }
    }
}

#[test]
fn held_loose_rotation_carrying_load_fails() {
    let mut m = wall_truss();
    load(&mut m, "E", MZ, 1000.0);
    let res = analyze(&m, &Settings { hold_loose_rotations: true, ..Settings::default() }).unwrap();
    match &res.combos["Combo 1"] {
        ComboOutcome::Failed(StructError::Invalid { what }) => assert_eq!(what, "a held loose rotation at E carries load"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn double_twist_release_refused_when_off() {
    let mut m = m_cantilever_end_load();
    let r = &mut m.members.get_mut("M1").unwrap().releases;
    r[3] = true;
    r[9] = true;
    match analyze(&m, &Settings::default()) {
        Err(StructError::Invalid { what }) => assert_eq!(what, "member M1 has its twist released at both ends"),
        other => panic!("{other:?}"),
    }
    // With the option on, the loose tip rotation is held and the tip load is carried as before.
    let c = solve_with(&m, &Settings { hold_loose_rotations: true, ..Settings::default() });
    close(d(&c, "N2", FY), -P * L.powi(3) / (3.0 * E * I), 1.0);
    assert!(!m.members["M1"].releases[4], "the caller's model is never changed");
}

/// A (0) - B (600) - C (1600) along `dir`: AB and BC release twist and bending about local y at both
/// ends and keep bending about local z (continuous at B). A holds translations, C holds DY and DZ,
/// B holds DZ; 1000 N down Y at B.
fn collinear_pair(dir: [f64; 3]) -> Model {
    let mut m = base();
    for (n, s) in [("A", 0.0), ("B", 600.0), ("C", 1600.0)] {
        node(&mut m, n, s * dir[0], s * dir[1], s * dir[2]);
    }
    for (name, i, j) in [("AB", "A", "B"), ("BC", "B", "C")] {
        let r = &mut member(&mut m, name, i, j).releases;
        for k in [3, 4, 9, 10] {
            r[k] = true;
        }
    }
    hold(&mut m, "A", [true, true, true, false, false, false]);
    hold(&mut m, "C", [false, true, true, false, false, false]);
    hold(&mut m, "B", [false, false, true, false, false, false]);
    load(&mut m, "B", FY, -P);
    m
}

#[test]
fn collinear_partial_releases_hold_only_free_axes() {
    let m = collinear_pair([1.0, 0.0, 0.0]);
    let c = solve_with(&m, &Settings { hold_loose_rotations: true, ..Settings::default() });
    // Simply supported 1600 beam, continuous at B, load at a = 600: δ = P a² b² / (3 E Iz L).
    let (a, b, l): (f64, f64, f64) = (600.0, 1000.0, 1600.0);
    close(d(&c, "B", FY), -P * a * a * b * b / (3.0 * E * I * l), 1.0);
    // B's RZ is not held: it turns with the beam.
    assert!(d(&c, "B", MZ).abs() > 1e-9);
    assert!(!c.reactions.contains_key("B") || c.reactions["B"][MZ] == 0.0);
}

#[test]
fn skewed_dependent_axes_left_unstable() {
    // The same pair 30° up in XZ: the free directions at B are not global axes, so B is not held.
    let (s, co) = (30f64.to_radians().sin(), 30f64.to_radians().cos());
    let m = collinear_pair([co, 0.0, s]);
    let (motions, _) = unstable(&m, &Settings { hold_loose_rotations: true, ..Settings::default() });
    assert!(motions.iter().any(|mo| mo.description.starts_with("spin about") && mo.nodes == ["B"]), "{motions:?}");
}

// ---- tension/compression-only elements and one-way springs (PyNite's active/inactive iteration) ----

fn combo_of(r: &Results, name: &str) -> ComboResults {
    match r.combos.get(name) {
        Some(ComboOutcome::Solved(c)) => c.clone(),
        other => panic!("{name}: {other:?}"),
    }
}

/// A simple span A - M - B along X (A holds DX, DY, DZ, RX; B holds DY, DZ, RX) with a one-way `Minus`
/// spring under M and a load of +P at M in combination "up" and -P in "down".
fn one_way_spring_beam() -> Model {
    let mut m = base();
    node(&mut m, "A", 0.0, 0.0, 0.0);
    node(&mut m, "M", L / 2.0, 0.0, 0.0);
    node(&mut m, "B", L, 0.0, 0.0);
    member(&mut m, "Ma", "A", "M");
    member(&mut m, "Mb", "M", "B");
    hold(&mut m, "A", [true, true, true, true, false, false]);
    hold(&mut m, "B", [false, true, true, true, false, false]);
    m.support_springs.push(SupportSpring { node: "M".into(), dof: FY, k: 100.0, direction: SpringDirection::Minus });
    load(&mut m, "M", FY, P);
    for (name, f) in [("up", 1.0), ("down", -1.0)] {
        m.combos.insert(name.into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), f)]), tags: vec![] });
    }
    m
}

/// An upward load lifts a `Minus` spring off: the spring reacts with 0 and the supports carry the
/// load (δ = P L³ / 48 E I, reactions -P/2); downward the spring works (δ = -P / (k + 48 E I / L³)).
#[test]
fn one_way_spring_lifts_off() {
    let m = one_way_spring_beam();
    let res = analyze(&m, &Settings::default()).unwrap();
    let kb = 48.0 * E * I / L.powi(3);

    let up = combo_of(&res, "up");
    close(d(&up, "M", FY), P / kb, 1e-3);
    assert_eq!(rx(&up, "M", FY), 0.0);
    close(rx(&up, "A", FY), -P / 2.0, P);
    close(rx(&up, "B", FY), -P / 2.0, P);
    assert_eq!(up.iterations, 2);
    assert!(up.statics.relative < 1e-9, "{:?}", up.statics);

    let down = combo_of(&res, "down");
    close(d(&down, "M", FY), -P / (100.0 + kb), 1e-3);
    close(rx(&down, "M", FY), 100.0 * P / (100.0 + kb), P);
    close(rx(&down, "A", FY) + rx(&down, "B", FY) + rx(&down, "M", FY), P, P);
    assert_eq!(down.iterations, 1);
    assert!(down.statics.relative < 1e-9, "{:?}", down.statics);
}

/// A tension-only member between two nodes in line: pulled it carries the load (δ = P L / E A),
/// pushed it goes slack, which leaves its end node a mechanism (the combination is unstable).
#[test]
fn tension_only_member_slack_under_compression() {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N2").kind = Behaviour::TensionOnly;
    hold(&mut m, "N1", [true; 6]);
    hold(&mut m, "N2", [false, true, true, true, true, true]);
    load(&mut m, "N2", 0, P);
    for (name, f) in [("pull", 1.0), ("push", -1.0)] {
        m.combos.insert(name.into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), f)]), tags: vec![] });
    }
    let res = analyze(&m, &Settings::default()).unwrap();
    let pull = combo_of(&res, "pull");
    close(d(&pull, "N2", 0), P * L / (E * A), 1e-9);
    assert!(pull.inactive_members.is_empty());
    assert_eq!(pull.iterations, 1);
    match &res.combos["push"] {
        ComboOutcome::Failed(StructError::Unstable { motions }) => assert!(motions.iter().any(|mo| mo.nodes == ["N2"]), "{motions:?}"),
        other => panic!("{other:?}"),
    }
}

/// A compression-only spring between two nodes: pushed it carries the load (δ = P / k), pulled it
/// goes slack and its end node, held by a second spring, carries all of it; the slack spring reports 0.
#[test]
fn compression_only_spring_slack_under_tension() {
    let mut m = base();
    for (n, x) in [("G0", 0.0), ("A", 100.0), ("G1", 200.0)] {
        node(&mut m, n, x, 0.0, 0.0);
        hold(&mut m, n, if n == "A" { [false, true, true, true, true, true] } else { [true; 6] });
    }
    m.springs.insert("S0".into(), Spring { i: "G0".into(), j: "A".into(), k: 4.0, kind: Behaviour::CompressionOnly });
    m.springs.insert("S1".into(), Spring { i: "A".into(), j: "G1".into(), k: 6.0, kind: Behaviour::Both });
    load(&mut m, "A", 0, 10.0);
    for (name, f) in [("pull", 1.0), ("push", -1.0)] {
        m.combos.insert(name.into(), Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), f)]), tags: vec![] });
    }
    let res = analyze(&m, &Settings::default()).unwrap();
    // +X load moves A towards G1: S0 stretches (tension) and goes slack, S1 carries it.
    let pull = combo_of(&res, "pull");
    close(d(&pull, "A", 0), 10.0 / 6.0, 1.0);
    assert_eq!(pull.inactive_springs, ["S0"]);
    assert_eq!(pull.spring_axial["S0"], 0.0);
    assert_eq!(pull.iterations, 2);
    // -X load moves A towards G0: S0 is compressed and works with S1.
    let push = combo_of(&res, "push");
    close(d(&push, "A", 0), -10.0 / 10.0, 1.0);
    assert!(push.inactive_springs.is_empty());
    assert_eq!(push.iterations, 1);
}

/// A natural limit cycle (found as a never-converging model of the hostile-input generator, shrunk
/// by hand). N2 hangs on a support spring (k = 1000) from a compression-only member M1 along X
/// that carries an axial load of -1 N/mm. Active, the member is squeezed by its load but its tip
/// end is pulled by the spring (axial < 0 there), so it goes slack. Slack, the tip moves by -W/2k
/// and the end displacements say compression, so it comes back. For ever. "calm" (a tip load of -1000
/// and no member load) settles at once.
fn alternating() -> Model {
    let mut m = base();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", L, 0.0, 0.0);
    member(&mut m, "M1", "N1", "N2").kind = Behaviour::CompressionOnly;
    hold(&mut m, "N1", [true; 6]);
    hold(&mut m, "N2", [false, true, true, true, true, true]);
    m.support_springs.push(SupportSpring { node: "N2".into(), dof: 0, k: 1000.0, direction: SpringDirection::Both });
    m.member_dist_loads.push(MemberDistLoad { member: "M1".into(), dir: LoadDir::Fx, w1: -1.0, w2: -1.0, x1: None, x2: None, case: "Cycle".into() });
    m.node_loads.push(NodeLoad { node: "N2".into(), dof: 0, p: -1000.0, case: "Calm".into() });
    for case in ["Calm", "Cycle"] {
        m.combos.insert(case.to_lowercase(), Combo { factors: BTreeMap::from([(case.to_string(), 1.0)]), tags: vec![] });
    }
    m
}

#[test]
fn alternating_case_reports_not_converged() {
    let m = alternating();
    let res = analyze(&m, &Settings { max_iter: 3, ..Settings::default() }).unwrap();
    assert_eq!(res.combos["cycle"], ComboOutcome::Failed(StructError::NotConverged { combo: "cycle".into(), iterations: 3 }));
    let calm = combo_of(&res, "calm");
    assert_eq!(calm.iterations, 1);
    // The default limit (30) gives up too, and a limit above 30 is 30.
    for max_iter in [30, 1000] {
        let res = analyze(&m, &Settings { max_iter, ..Settings::default() }).unwrap();
        assert_eq!(res.combos["cycle"], ComboOutcome::Failed(StructError::NotConverged { combo: "cycle".into(), iterations: 30 }));
        assert!(matches!(res.combos["calm"], ComboOutcome::Solved(_)));
    }
}

/// `max_iter` 0 means one solve, as 1 does: the "up" combination needs two and gives up after one;
/// "down" settles at once.
#[test]
fn max_iter_zero_is_one() {
    let m = one_way_spring_beam();
    let zero = analyze(&m, &Settings { max_iter: 0, ..Settings::default() }).unwrap();
    let one = analyze(&m, &Settings { max_iter: 1, ..Settings::default() }).unwrap();
    assert_eq!(zero.combos["up"], ComboOutcome::Failed(StructError::NotConverged { combo: "up".into(), iterations: 1 }));
    assert_eq!(combo_of(&zero, "down").iterations, 1);
    assert_eq!(zero.combos, one.combos);
}

#[test]
fn settings_tolerances_validated() {
    let m = cantilever();
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
        for (field, s) in [
            ("spring_tolerance", Settings { spring_tolerance: bad, ..Settings::default() }),
            ("member_tolerance", Settings { member_tolerance: bad, ..Settings::default() }),
        ] {
            match analyze(&m, &s) {
                Err(StructError::Invalid { what }) => assert!(what.contains(field), "{what}"),
                other => panic!("{field} = {bad}: {other:?}"),
            }
        }
    }
    assert!(analyze(&m, &Settings { spring_tolerance: 0.0, member_tolerance: 1e-3, ..Settings::default() }).is_ok());
}

/// Pinned column N1-N3 along X (roller at N3), split at mid-height N2, axial force `n` at N3
/// (negative = compression) and side load `h` at N2; P-Delta on or off.
fn column(n: f64, h: f64, p_delta: bool) -> Result<ComboResults, StructError> {
    let mut m = span(L / 2.0, PIN, ROLLER);
    load(&mut m, "N3", 0, n);
    load(&mut m, "N2", FY, h);
    let r = analyze(&m, &Settings { p_delta, ..Settings::default() })?;
    match r.combos.get("Combo 1") {
        Some(ComboOutcome::Solved(c)) => Ok(c.clone()),
        Some(ComboOutcome::Failed(e)) => Err(e.clone()),
        None => panic!("no Combo 1"),
    }
}

/// Euler: P_cr = π²EI/L². A side load H at mid-height of a pinned column under axial compression
/// N = α P_cr deflects δ0 · 3(tan u − u)/u³, u = (π/2)√α (Timoshenko & Gere, beam-column with a
/// central load). PyNite's P-Delta (one geometric-stiffness solve, two cubic pieces) lands within 1%.
#[test]
fn p_delta_amplifies_a_compressed_column() {
    let pcr = std::f64::consts::PI.powi(2) * E * I / (L * L);
    let (alpha, h) = (0.5, 10.0);
    let lin = column(-alpha * pcr, h, false).unwrap();
    let pd = column(-alpha * pcr, h, true).unwrap();
    let u = std::f64::consts::FRAC_PI_2 * alpha.sqrt();
    let want = 3.0 * (u.tan() - u) / u.powi(3);
    let got = d(&pd, "N2", FY) / d(&lin, "N2", FY);
    assert!((got / want - 1.0).abs() < 0.01, "amplification {got}, closed form {want}");
    close(d(&lin, "N2", FY), h * L.powi(3) / (48.0 * E * I), 1.0);
    // Tension stiffens.
    let t = column(alpha * pcr, h, true).unwrap();
    assert!(d(&t, "N2", FY) < d(&lin, "N2", FY) && d(&t, "N2", FY) > 0.0);
}

/// Past the buckling load the P-Delta stiffness has no stable answer: refused, never a number.
#[test]
fn p_delta_past_buckling_is_refused() {
    let pcr = std::f64::consts::PI.powi(2) * E * I / (L * L);
    assert!(column(-1.5 * pcr, 10.0, false).is_ok());
    match column(-1.5 * pcr, 10.0, true) {
        Err(StructError::Buckled { combo }) => assert_eq!(combo, "Combo 1"),
        other => panic!("{other:?}"),
    }
}

/// The statics check sums about the undeformed shape, which a P-Delta answer does not balance about.
#[test]
fn p_delta_refuses_the_statics_check() {
    let m = span(L / 2.0, PIN, ROLLER);
    match analyze(&m, &Settings { p_delta: true, statics_is_error: true, ..Settings::default() }) {
        Err(StructError::Invalid { what }) => assert!(what.contains("P-Delta"), "{what}"),
        other => panic!("{other:?}"),
    }
}

// ---- Modal analysis (N, mm, tonnes: g = 9806.65 mm/s^2) ----

const G_MM: f64 = 9806.65;

fn modal_settings(n: usize) -> ModalSettings {
    ModalSettings { modes: n, mass_combo: "Combo 1".into(), mass_direction: GlobalDir::FZ, gravity: G_MM, hold_loose_rotations: false }
}

/// A cantilever along X in `pieces` pieces, fixed at N0, with its self-weight as mass.
fn modal_cantilever(pieces: usize, section: Section) -> Model {
    let mut m = base();
    m.sections.insert("T".into(), section);
    for k in 0..=pieces {
        node(&mut m, &format!("N{k}"), L * k as f64 / pieces as f64, 0.0, 0.0);
    }
    member(&mut m, "M1", "N0", &format!("N{pieces}"));
    hold(&mut m, "N0", [true; 6]);
    m.self_weight.push(SelfWeight { dir: GlobalDir::FZ, factor: -1.0, case: DEFAULT_CASE.into() });
    m
}

/// Bending: f_n = beta_n^2 / (2 pi L^2) sqrt(EI / mu), mu = rho A / g, beta = 1.8751, 4.6941, 7.8548.
/// The tube bends alike about y and z, so the modes come in equal pairs. Twenty pieces: within 0.01%.
#[test]
fn modal_cantilever_bending_pairs() {
    let r = modes(&modal_cantilever(20, Section { a: A, iy: I, iz: I, j: J, zy: None, zz: None }), &modal_settings(6)).unwrap();
    let mu = RHO * A / G_MM;
    for (k, beta) in [1.875104_f64, 4.694091, 7.854757].iter().enumerate() {
        let want = beta * beta / (2.0 * std::f64::consts::PI * L * L) * (E * I / mu).sqrt();
        for f in &r.frequencies[2 * k..2 * k + 2] {
            assert!((f / want - 1.0).abs() < 1e-4, "mode pair {}: {f} vs {want}", k + 1);
        }
    }
    // Signed so the largest translation is positive: the tip, in the first mode.
    let tip = r.shapes[0]["N20"];
    assert!(tip[1].abs().max(tip[2].abs()) > 0.0 && tip[1] + tip[2] > 0.0, "{tip:?}");
}

/// Torsion, with bending made very stiff: f = (1/4L) sqrt(G J / (rho_m Ip)), Ip = Iy + Iz (the polar
/// mass moment; PyNite would use J). Twenty pieces: within 0.1%.
#[test]
fn modal_cantilever_torsion_uses_the_polar_inertia() {
    let (iy, iz) = (1e9, 2e9);
    let r = modes(&modal_cantilever(20, Section { a: A, iy, iz, j: J, zy: None, zz: None }), &modal_settings(1)).unwrap();
    let want = (G * J / (RHO / G_MM * (iy + iz))).sqrt() / (4.0 * L);
    assert!((r.frequencies[0] / want - 1.0).abs() < 1e-3, "{} vs {want}", r.frequencies[0]);
}

/// A massless cantilever with a tip weight W in Z: one mode at sqrt(3EI / (L^3 W / g)) / 2 pi in Z, one
/// in Y (the lumped mass is on all three translations, as in PyNite), then the axial one.
#[test]
fn modal_tip_mass() {
    let mut m = cantilever();
    let w = 500.0;
    load(&mut m, "N2", FZ, -w);
    let r = modes(&m, &modal_settings(3)).unwrap();
    let bend = (3.0 * E * I / L.powi(3) / (w / G_MM)).sqrt() / (2.0 * std::f64::consts::PI);
    let axial = (E * A / L / (w / G_MM)).sqrt() / (2.0 * std::f64::consts::PI);
    for (got, want) in r.frequencies.iter().zip([bend, bend, axial]) {
        assert!((got / want - 1.0).abs() < 1e-5, "{got} vs {want}");
    }
}

#[test]
fn modal_refuses_bad_settings_and_massless_models() {
    let m = cantilever();
    for s in [
        ModalSettings { modes: 0, ..modal_settings(1) },
        ModalSettings { modes: MAX_MODES + 1, ..modal_settings(1) },
        ModalSettings { gravity: 0.0, ..modal_settings(1) },
        ModalSettings { gravity: f64::NAN, ..modal_settings(1) },
        ModalSettings { mass_combo: "nope".into(), ..modal_settings(1) },
    ] {
        assert!(matches!(modes(&m, &s), Err(StructError::Invalid { .. })), "{s:?}");
    }
    match modes(&m, &modal_settings(1)) {
        Err(StructError::Invalid { what }) => assert!(what.contains("massless"), "{what}"),
        other => panic!("{other:?}"),
    }
    let mut unstable = base();
    node(&mut unstable, "N1", 0.0, 0.0, 0.0);
    node(&mut unstable, "N2", L, 0.0, 0.0);
    member(&mut unstable, "M1", "N1", "N2");
    unstable.self_weight.push(SelfWeight { dir: GlobalDir::FZ, factor: -1.0, case: DEFAULT_CASE.into() });
    assert!(matches!(modes(&unstable, &modal_settings(1)), Err(StructError::Unstable { .. })));
}

// ---- Pushover: plastic collapse loads by the mechanism method (each test names its mechanism) ----
// fy = 250 MPa, Zz = 4e5 mm^3, so Mp = 1e8 N mm; Orbison's surface gives exactly Mp in pure bending
// and Py in pure axial force. Every push is 1.2 x the collapse load, so collapse is at 1/1.2.

const FYLD: f64 = 250.0;
const ZZ: f64 = 4e5;
const MP: f64 = FYLD * ZZ;
const SPAN: f64 = 4000.0;
const PLANAR: [bool; 6] = [false, false, true, true, true, false];
const AT_COLLAPSE: f64 = 1.0 / 1.2;

fn plastic_model(a: f64) -> Model {
    let mut m = Model::default();
    m.materials.insert("S".into(), Material { e: E, g: G, nu: 0.3, weight_density: RHO, fy: Some(FYLD) });
    m.sections.insert("T".into(), Section { a, iy: 4e6, iz: 4e7, j: 1e6, zy: Some(1e5), zz: Some(ZZ) });
    m.combos.insert("Primary".into(), Combo { factors: BTreeMap::new(), tags: vec![] });
    m.combos.insert("Push".into(), Combo { factors: BTreeMap::from([("Push".into(), 1.0)]), tags: vec![] });
    m
}

fn push_load(m: &mut Model, n: &str, dof: usize, p: f64) {
    m.node_loads.push(NodeLoad { node: n.into(), dof, p, case: "Push".into() });
}

fn push_settings(steps: usize) -> PushoverSettings {
    PushoverSettings {
        push_combo: "Push".into(),
        steps,
        max_retries: 30,
        p_delta: false,
        control: None,
        combo_tags: None,
        hold_loose_rotations: false,
    }
}

fn pushed(m: &Model, s: &PushoverSettings) -> (ComboResults, PushCurve) {
    let r = pushover(m, s).unwrap();
    match (r.results.combos.get("Primary"), r.curves.get("Primary")) {
        (Some(ComboOutcome::Solved(c)), Some(curve)) => (c.clone(), curve.clone()),
        other => panic!("{other:?}"),
    }
}

fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs().max(1e-12), "got {got}, want {want}");
}

/// A beam along X with mid node b, fixed at a; c a roller (propped cantilever) or fixed.
fn plastic_beam(fixed_far: bool, push: f64) -> Model {
    let mut m = plastic_model(5000.0);
    node(&mut m, "a", 0.0, 0.0, 0.0);
    node(&mut m, "b", SPAN / 2.0, 0.0, 0.0);
    node(&mut m, "c", SPAN, 0.0, 0.0);
    member(&mut m, "M", "a", "c");
    hold(&mut m, "a", [true; 6]);
    hold(&mut m, "b", PLANAR);
    hold(&mut m, "c", if fixed_far { [true; 6] } else { [false, true, true, true, true, false] });
    push_load(&mut m, "b", FY, push);
    m
}

#[test]
fn pushover_propped_cantilever_collapses_at_6mp_over_l() {
    // Beam mechanism, hinges at the fixed end and under the load: P = 6 Mp / L. The fixed end
    // yields first, at 16 Mp / 3L (its elastic moment is 3PL/16).
    for sign in [-1.0, 1.0] {
        let (r, c) = pushed(&plastic_beam(false, sign * 1.2 * 6.0 * MP / SPAN), &push_settings(50));
        assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
        near(c.load_factor, AT_COLLAPSE, 1e-9);
        assert_eq!(c.hinges.len(), 2, "{:?}", c.hinges);
        assert_eq!((c.hinges[0].member.as_str(), c.hinges[0].x), ("M", 0.0));
        near(c.hinges[0].load_factor, 16.0 / 3.0 / 6.0 * AT_COLLAPSE, 1e-9);
        near(c.hinges[1].x, SPAN / 2.0, 1e-12);
        near(c.hinges[1].load_factor, AT_COLLAPSE, 1e-9);
        near(r.member_end_forces["M"][MZ].abs(), MP, 1e-6);
        assert!(r.statics.relative < 1e-9, "{:?}", r.statics);
    }
}

#[test]
fn pushover_fixed_beam_collapses_at_8mp_over_l() {
    // Both ends and the middle reach Mp together (elastic moments PL/8 at all three): P = 8 Mp / L.
    for sign in [-1.0, 1.0] {
        let (r, c) = pushed(&plastic_beam(true, sign * 1.2 * 8.0 * MP / SPAN), &push_settings(20));
        assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
        near(c.load_factor, AT_COLLAPSE, 1e-9);
        let xs: Vec<f64> = c.hinges.iter().map(|h| h.x).collect();
        assert_eq!(xs.len(), 3, "{xs:?}");
        for x in [0.0, SPAN / 2.0, SPAN] {
            assert!(xs.iter().any(|h| (h - x).abs() < 1e-9), "{xs:?}");
        }
        assert!(r.statics.relative < 1e-9, "{:?}", r.statics);
    }
}

#[test]
fn pushover_portal_frame_takes_the_combined_mechanism() {
    // Fixed-base portal, h = 3 m, L = 4 m, H at the top of the left column and V at mid-span,
    // H = V. Mechanisms: beam V = 8Mp/L, sway H = 4Mp/h, combined Hh + VL/2 = 6Mp (the lowest;
    // the moment left at the free corner is 3Mp - VL/2 = 0.6 Mp). A huge A keeps the axial forces
    // off the yield surface (p^2 ~ 1e-9).
    let (h, l) = (3000.0, SPAN);
    let v = 1.2 * 6.0 * MP / (h + l / 2.0);
    let mut m = plastic_model(1e7);
    for (n, x, y) in [("A", 0.0, 0.0), ("B", 0.0, h), ("C", l / 2.0, h), ("D", l, h), ("E", l, 0.0)] {
        node(&mut m, n, x, y, 0.0);
    }
    member(&mut m, "left", "A", "B");
    member(&mut m, "beam", "B", "D");
    member(&mut m, "right", "E", "D");
    hold(&mut m, "A", [true; 6]);
    hold(&mut m, "E", [true; 6]);
    for n in ["B", "C", "D"] {
        hold(&mut m, n, PLANAR);
    }
    push_load(&mut m, "B", 0, v);
    push_load(&mut m, "C", FY, -v);
    let (r, c) = pushed(&m, &push_settings(40));
    assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
    near(c.load_factor, AT_COLLAPSE, 1e-6);
    assert!(c.hinges.iter().any(|x| x.member == "left" && x.x == 0.0), "{:?}", c.hinges);
    assert!(c.hinges.iter().any(|x| x.member == "right" && x.x == 0.0), "{:?}", c.hinges);
    assert!(c.hinges.iter().any(|x| x.member == "beam" && (x.x - l / 2.0).abs() < 1e-9), "{:?}", c.hinges);
    assert!(!c.hinges.iter().any(|x| x.member == "left" && x.x > 0.0), "the free corner B must not yield: {:?}", c.hinges);
    assert!(r.statics.relative < 1e-9, "{:?}", r.statics);
}

#[test]
fn pushover_bar_yields_at_py() {
    for sign in [-1.0, 1.0] {
        let mut m = plastic_model(5000.0);
        node(&mut m, "a", 0.0, 0.0, 0.0);
        node(&mut m, "b", 1000.0, 0.0, 0.0);
        member(&mut m, "M", "a", "b");
        hold(&mut m, "a", [true; 6]);
        hold(&mut m, "b", [false, true, true, true, true, true]);
        push_load(&mut m, "b", 0, sign * 1.2 * FYLD * 5000.0);
        let (r, c) = pushed(&m, &push_settings(10));
        assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
        near(c.load_factor, AT_COLLAPSE, 1e-9);
        near(r.member_end_forces["M"][0].abs(), FYLD * 5000.0, 1e-9);
    }
}

#[test]
fn pushover_cantilever_hinge_lands_on_the_p_m_surface() {
    // Axial compression 0.5 Py (primary), then a tip load: the base yields where Orbison's surface
    // gives m_z^2 = (1 - p^2) / (1 + 3.5 p^2) = 0.4, so H = sqrt(0.4) Mp / L. Both signs of H, so
    // the axial force and the moment have the same and opposite signs.
    let (a, len) = (5000.0, 2000.0);
    let py = FYLD * a;
    let hc = 0.4_f64.sqrt() * MP / len;
    for sign in [-1.0, 1.0] {
        let mut m = plastic_model(a);
        node(&mut m, "a", 0.0, 0.0, 0.0);
        node(&mut m, "b", len, 0.0, 0.0);
        member(&mut m, "M", "a", "b");
        hold(&mut m, "a", [true; 6]);
        hold(&mut m, "b", PLANAR);
        m.node_loads.push(NodeLoad { node: "b".into(), dof: 0, p: -0.5 * py, case: "Dead".into() });
        m.combos.get_mut("Primary").unwrap().factors.insert("Dead".into(), 1.0);
        push_load(&mut m, "b", FY, sign * 1.2 * hc);
        let (r, c) = pushed(&m, &push_settings(25));
        assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
        near(c.load_factor, AT_COLLAPSE, 1e-9);
        let f = r.member_end_forces["M"];
        let (p, mz) = (f[0] / py, f[MZ] / MP);
        near(p * p + mz * mz + 3.5 * p * p * mz * mz, 1.0, 1e-8);
        near(p.abs(), 0.5, 1e-9);
    }
}

#[test]
fn pushover_p_delta_collapses_earlier_and_balances_in_the_deformed_shape() {
    // The same column with P-Delta: the base moment is H L + P δ (equilibrium of the deflected
    // cantilever, which the geometric stiffness keeps exactly), so the hinge comes earlier.
    let (a, len) = (5000.0, 2000.0);
    let py = FYLD * a;
    let hc = 0.4_f64.sqrt() * MP / len;
    let mut m = plastic_model(a);
    node(&mut m, "a", 0.0, 0.0, 0.0);
    node(&mut m, "b", len, 0.0, 0.0);
    member(&mut m, "M", "a", "b");
    hold(&mut m, "a", [true; 6]);
    hold(&mut m, "b", PLANAR);
    m.node_loads.push(NodeLoad { node: "b".into(), dof: 0, p: -0.5 * py, case: "Dead".into() });
    m.combos.get_mut("Primary").unwrap().factors.insert("Dead".into(), 1.0);
    push_load(&mut m, "b", FY, 1.2 * hc);
    let (r, c) = pushed(&m, &PushoverSettings { p_delta: true, ..push_settings(25) });
    assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
    assert!(c.load_factor < AT_COLLAPSE - 1e-3, "{}", c.load_factor);
    let f = r.member_end_forces["M"];
    let (h, delta) = (c.load_factor * 1.2 * hc, r.displacements["b"][FY]);
    near(f[MZ].abs(), h * len + 0.5 * py * delta.abs(), 1e-6);
    let (p, mz) = (f[0] / py, f[MZ] / MP);
    near(p * p + mz * mz + 3.5 * p * p * mz * mz, 1.0, 1e-6);
    assert!(r.p_delta);
}

#[test]
fn pushover_below_yield_adds_up_to_the_linear_answer() {
    // Half the first-yield load: every step is elastic, so the sum of the steps is the linear solve.
    let mut m = plastic_beam(false, -0.5 * 16.0 / 3.0 * MP / SPAN);
    let (r, c) = pushed(&m, &push_settings(7));
    assert_eq!((c.status, c.load_factor, c.points.len()), (PushStatus::Completed, 1.0, 8));
    assert!(c.hinges.is_empty());
    m.combos.remove("Primary");
    let lin = analyze(&m, &Settings::default()).unwrap();
    let want = combo_of(&lin, "Push");
    for (n, d) in &want.displacements {
        for (k, (got, want)) in r.displacements[n].iter().zip(d).enumerate() {
            assert!((got - want).abs() <= 1e-9 * (1.0 + want.abs()), "{n}[{k}]");
        }
    }
    near(r.reactions["a"][MZ], want.reactions["a"][MZ], 1e-9);
}

#[test]
fn pushover_stops_at_the_control_limit() {
    let mut s = push_settings(50);
    s.control = Some(Control { node: "b".into(), dof: FY, limit: 1e-9 });
    let (_, c) = pushed(&plastic_beam(false, -1.2 * 6.0 * MP / SPAN), &s);
    assert_eq!((c.status, c.points.len()), (PushStatus::ControlLimit, 2));
    near(c.load_factor, 1.0 / 50.0, 1e-12);
    assert!(c.points[1].control.unwrap().abs() >= 1e-9);
}

#[test]
fn pushover_refusals() {
    let good = plastic_beam(false, -1.0e5);
    let err = |m: &Model, s: &PushoverSettings| pushover(m, s).unwrap_err().to_string();
    assert!(err(&good, &PushoverSettings { steps: 0, ..push_settings(1) }).contains("steps"));
    assert!(err(&good, &PushoverSettings { push_combo: "nope".into(), ..push_settings(1) }).contains("push_combo"));
    let mut m = good.clone();
    m.sections.get_mut("T").unwrap().zz = None;
    assert!(err(&m, &push_settings(1)).contains("zy, zz"));
    let mut m = good.clone();
    m.members.get_mut("M").unwrap().kind = Behaviour::TensionOnly;
    assert!(err(&m, &push_settings(1)).contains("not supported yet"));
    let mut m = good.clone();
    m.combos.remove("Primary");
    assert!(err(&m, &push_settings(1)).contains("primary"));
    // Primary loads past yield: a combination failure, not a panic.
    let mut m = good.clone();
    m.node_loads.push(NodeLoad { node: "b".into(), dof: FY, p: -1e6, case: "Dead".into() });
    m.combos.get_mut("Primary").unwrap().factors.insert("Dead".into(), 1.0);
    let r = pushover(&m, &push_settings(1)).unwrap();
    assert!(matches!(r.results.combos.get("Primary"), Some(ComboOutcome::Failed(StructError::Pushover { .. }))), "{:?}", r.results.combos);
}
