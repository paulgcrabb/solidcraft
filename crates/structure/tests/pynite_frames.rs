//! PyNite's own frame tests, ported to `Model` (same node, member, case and combination names,
//! same expected values and tolerances). Adapted from PyNite 3.2.1 `Testing/` (MIT, see the notice
//! in `lib.rs`): test_2D_frames, test_continuous_beam, test_end_releases, test_instability,
//! test_loads, test_member_internal_results, test_member_rotation, test_reactions, test_sloped_beam,
//! test_spring_support, test_springs, test_support_settlement, test_TC_analysis, test_torsion, test_unstable_structure,
//! test_reanalysis, test_AISC_PDelta_benchmarks and test_modal_analysis. Units differ from test to test (kip/in, kip/ft, N/m) exactly as in PyNite; the
//! solver does not care.
//!
//! PyNite's `Fy`/`FY` load names map to `LoadDir::Fy`/`LoadDir::FY`; its results to `ComboResults`
//! (`RxnFY` is `reactions[n][1]`, `DY` is `displacements[n][1]`, ...) and `MemberView`.

use std::collections::BTreeMap;

use solidcraft_structure::*;

const DX: usize = 0;
const DY: usize = 1;
const DZ: usize = 2;
const MXD: usize = 3;
const RZ: usize = 5;

fn model() -> Model {
    Model::default()
}

fn mat(m: &mut Model, name: &str, e: f64, g: f64, nu: f64, rho: f64) {
    m.materials.insert(name.into(), Material { e, g, nu, weight_density: rho, fy: None });
}

fn sec(m: &mut Model, name: &str, a: f64, iy: f64, iz: f64, j: f64) {
    m.sections.insert(name.into(), Section { a, iy, iz, j, zy: None, zz: None });
}

fn node(m: &mut Model, n: &str, x: f64, y: f64, z: f64) {
    m.nodes.insert(n.into(), Node { x, y, z });
}

fn mem<'a>(m: &'a mut Model, name: &str, i: &str, j: &str, material: &str, section: &str) -> &'a mut Member {
    m.members.insert(
        name.into(),
        Member {
            i: i.into(),
            j: j.into(),
            material: material.into(),
            section: section.into(),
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

/// `bits` = DX DY DZ RX RY RZ as '1' (held) or '0'.
fn sup(m: &mut Model, n: &str, bits: &str) {
    let mut s = [false; 6];
    for (k, c) in bits.chars().enumerate() {
        s[k] = c == '1';
    }
    m.supports.insert(n.into(), s);
}

/// Release the listed member end DOFs (PyNite order Dxi Dyi Dzi Rxi Ryi Rzi Dxj ... Rzj = 0..12).
fn rel(m: &mut Model, member: &str, idx: &[usize]) {
    let r = &mut m.members.get_mut(member).unwrap().releases;
    for k in idx {
        r[*k] = true;
    }
}

fn nload(m: &mut Model, n: &str, dof: usize, p: f64) {
    m.node_loads.push(NodeLoad { node: n.into(), dof, p, case: DEFAULT_CASE.into() });
}

fn pt(m: &mut Model, member: &str, dir: LoadDir, p: f64, x: f64, case: &str) {
    m.member_point_loads.push(MemberPointLoad { member: member.into(), dir, p, x, case: case.into() });
}

fn dist(m: &mut Model, member: &str, dir: LoadDir, w1: f64, w2: f64, span: Option<(f64, f64)>, case: &str) {
    m.member_dist_loads.push(MemberDistLoad { member: member.into(), dir, w1, w2, x1: span.map(|s| s.0), x2: span.map(|s| s.1), case: case.into() });
}

fn combo(m: &mut Model, name: &str, factors: &[(&str, f64)], tags: &[&str]) {
    m.combos.insert(
        name.into(),
        Combo {
            factors: factors.iter().map(|(c, f)| (c.to_string(), *f)).collect::<BTreeMap<_, _>>(),
            tags: tags.iter().map(|t| t.to_string()).collect(),
        },
    );
}

fn run_with(m: &Model, s: &Settings, combo: &str) -> (Results, ComboResults) {
    let r = analyze(m, s).unwrap();
    match r.combos.get(combo) {
        Some(ComboOutcome::Solved(c)) => {
            let c = c.clone();
            (r, c)
        }
        other => panic!("{combo}: {other:?}"),
    }
}

fn run(m: &Model, combo: &str) -> (Results, ComboResults) {
    run_with(m, &Settings::default(), combo)
}

fn run_c1(m: &Model) -> ComboResults {
    run(m, "Combo 1").1
}

/// Every selected combination of `m` fails as unstable.
fn assert_unstable(m: &Model) {
    let r = analyze(m, &Settings::default()).unwrap();
    assert!(!r.combos.is_empty());
    for (name, o) in &r.combos {
        assert!(matches!(o, ComboOutcome::Failed(StructError::Unstable { .. })), "{name}: {o:?}");
    }
}

/// `assertAlmostEqual(got / want, 1.0, places)`: |ratio - 1| < 0.5 * 10^-places (the stricter half
/// unit; PyNite rounds the difference to `places` decimals).
fn ratio(got: f64, want: f64, places: i32) {
    assert!((got / want - 1.0).abs() < 0.5 * 10f64.powi(-places), "got {got}, want {want}");
}

/// `math.isclose(got, want, abs_tol=tol)`: only for ports of `math.isclose` (its default relative 1e-9 applies).
fn near(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol.max(1e-9 * want.abs().max(got.abs())), "got {got}, want {want} (tol {tol})");
}

/// Absolute-only: `assertAlmostEqual(got, want, places)` is `|diff| < 0.5e-places`; `round(x, n) == v` is
/// `|diff| < 0.5e-n`; `pytest.approx(0.0)` is an absolute 1e-12. No relative floor.
fn near_abs(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() < tol, "got {got}, want {want} (tol {tol})");
}

fn view<'a>(res: &'a Results, combo: &str, member: &str) -> MemberView<'a> {
    res.member(combo, member).unwrap()
}

// ---- test_2D_frames.py ----

/// test_2D_frames.py::Test_2D_Frame::test_XY_gravity_load (Logan 5.30, kip and inch).
#[test]
fn xy_gravity_load() {
    let mut f = model();
    for (n, x, y) in [("N1", 0.0, 0.0), ("N2", 0.0, 360.0), ("N3", 180.0, 480.0), ("N4", 420.0, 480.0), ("N5", 600.0, 360.0), ("N6", 600.0, 0.0)] {
        node(&mut f, n, x, y, 0.0);
    }
    sup(&mut f, "N1", "111111");
    sup(&mut f, "N6", "111111");
    mat(&mut f, "Steel", 30000.0, 250.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut f, "FrameSection", 12.0, 250.0, 200.0, 250.0);
    for (k, (i, j)) in [("N1", "N2"), ("N2", "N3"), ("N3", "N4"), ("N4", "N5"), ("N5", "N6")].into_iter().enumerate() {
        mem(&mut f, &format!("M{}", k + 1), i, j, "Steel", "FrameSection");
    }
    nload(&mut f, "N3", DY, -30.0);
    nload(&mut f, "N4", DY, -30.0);
    let r = run_c1(&f);
    for (n, fx, fy, mz) in [("N1", 11.6877, 30.0, -1810.0745), ("N6", -11.6877, 30.0, 1810.0745)] {
        ratio(r.reactions[n][DX], fx, 2);
        ratio(r.reactions[n][DY], fy, 2);
        ratio(r.reactions[n][RZ], mz, 2);
    }
}

/// test_2D_frames.py::Test_2D_Frame::test_XY_member_ptload (feet and kips).
#[test]
fn xy_member_ptload() {
    let mut f = model();
    node(&mut f, "N1", 0.0, 0.0, 0.0);
    node(&mut f, "N2", 0.0, 7.667, 0.0);
    node(&mut f, "N3", 7.75, 7.667, 0.0);
    node(&mut f, "N4", 7.75, 0.0, 0.0);
    sup(&mut f, "N1", "111110");
    sup(&mut f, "N4", "111110");
    mat(&mut f, "Steel", 29000.0 * 144.0, 1111200.0 * 144.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut f, "FrameSection", 5.26 / 144.0, 18.3 / 12f64.powi(4), 82.7 / 12f64.powi(4), 0.346 / 12f64.powi(4));
    mem(&mut f, "M1", "N1", "N2", "Steel", "FrameSection");
    mem(&mut f, "M2", "N2", "N3", "Steel", "FrameSection");
    mem(&mut f, "M3", "N4", "N3", "Steel", "FrameSection");
    pt(&mut f, "M2", LoadDir::Fy, -5.0, 7.75 / 2.0, DEFAULT_CASE);
    dist(&mut f, "M2", LoadDir::Fy, -0.024, -0.024, None, DEFAULT_CASE);
    let r = run_c1(&f);
    ratio(r.displacements["N1"][RZ], 0.00022794540510395617, 2);
}

/// test_2D_frames.py::Test_2D_Frame::test_YZ_gravity_load (Logan 5.30 in the YZ plane).
#[test]
fn yz_gravity_load() {
    let mut f = model();
    for (n, y, z) in [("N1", 0.0, 0.0), ("N2", 360.0, 0.0), ("N3", 480.0, 180.0), ("N4", 480.0, 420.0), ("N5", 360.0, 600.0), ("N6", 0.0, 600.0)] {
        node(&mut f, n, 0.0, y, z);
    }
    sup(&mut f, "N1", "111111");
    sup(&mut f, "N6", "111111");
    mat(&mut f, "Steel", 30000.0, 250.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut f, "FrameSection1", 12.0, 250.0, 200.0, 250.0);
    sec(&mut f, "FrameSection2", 12.0, 200.0, 250.0, 250.0);
    for (name, i, j, s) in [
        ("M1", "N1", "N2", "FrameSection2"),
        ("M2", "N2", "N3", "FrameSection1"),
        ("M3", "N3", "N4", "FrameSection1"),
        ("M4", "N4", "N5", "FrameSection1"),
        ("M5", "N5", "N6", "FrameSection2"),
    ] {
        mem(&mut f, name, i, j, "Steel", s);
    }
    nload(&mut f, "N3", DY, -30.0);
    nload(&mut f, "N4", DY, -30.0);
    let r = run_c1(&f);
    for (n, fz, fy, mx) in [("N1", 11.6877, 30.0, 1810.0745), ("N6", -11.6877, 30.0, -1810.0745)] {
        ratio(r.reactions[n][DZ], fz, 2);
        ratio(r.reactions[n][DY], fy, 2);
        ratio(r.reactions[n][MXD], mx, 2);
    }
    for (n, dy, rx) in [("N3", -6.666757, 0.032), ("N4", -6.666757, -0.032)] {
        ratio(r.displacements[n][DY], dy, 2);
        ratio(r.displacements[n][MXD], rx, 2);
    }
}

/// test_2D_frames.py::Test_2D_Frame::test_XZ_ptload (simple beam along Z).
#[test]
fn xz_ptload() {
    let mut f = model();
    node(&mut f, "N1", 0.0, 0.0, 0.0);
    node(&mut f, "N2", 0.0, 0.0, 168.0);
    mat(&mut f, "Steel", 29000.0, 11400.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut f, "BeamSection", 20.0, 100.0, 150.0, 250.0);
    mem(&mut f, "M1", "N1", "N2", "Steel", "BeamSection");
    sup(&mut f, "N1", "111001");
    sup(&mut f, "N2", "111000");
    pt(&mut f, "M1", LoadDir::Fy, 5.0, 7.0 * 12.0, DEFAULT_CASE);
    let r = run_c1(&f);
    ratio(r.reactions["N1"][DY], -2.5, 2);
    ratio(r.reactions["N2"][DY], -2.5, 2);
}

/// test_2D_frames.py::Test_2D_Frame::test_Kassimali_3_35 (XZ plane, internal hinge, global member
/// loads, point load at a member end).
#[test]
fn kassimali_3_35() {
    let mut f = model();
    for (n, x, z) in [("A", 0.0, 0.0), ("B", 0.0, 24.0), ("C", 12.0, 0.0), ("D", 12.0, 24.0), ("E", 24.0, 12.0)] {
        node(&mut f, n, x, 0.0, z);
    }
    mat(&mut f, "Steel", 29000.0 * 144.0, 11200.0 * 144.0, 0.5, 490.0 / 1000.0);
    sec(&mut f, "FrameSection", 7.65 / 144.0, 17.3 / 12f64.powi(4), 204.0 / 12f64.powi(4), 0.3 / 12f64.powi(4));
    mem(&mut f, "AC", "A", "C", "Steel", "FrameSection");
    mem(&mut f, "BD", "B", "D", "Steel", "FrameSection");
    mem(&mut f, "CE", "C", "E", "Steel", "FrameSection");
    mem(&mut f, "ED", "E", "D", "Steel", "FrameSection");
    sup(&mut f, "A", "111000");
    sup(&mut f, "B", "111000");
    sup(&mut f, "E", "010000");
    rel(&mut f, "CE", &[11]);
    pt(&mut f, "AC", LoadDir::FZ, 20.0, 12.0, DEFAULT_CASE);
    dist(&mut f, "CE", LoadDir::FX, -1.5, -1.5, None, DEFAULT_CASE);
    dist(&mut f, "ED", LoadDir::FX, -1.5, -1.5, None, DEFAULT_CASE);
    // Deliberate difference from PyNite: as written, this plane frame has an out-of-plane mechanism
    // (K11's smallest eigenvalue is 2e-12 against 3.4e4, checked with PyNite's own matrix). PyNite
    // solves it only because the in-plane load has no component along that mode; we report every
    // singular structure as unstable (spec G5), so the model is refused ...
    assert_unstable(&f);
    // ... and the test runs with C and D held out of plane (DY), which leaves the in-plane problem,
    // and so PyNite's numbers, unchanged.
    sup(&mut f, "C", "010000");
    sup(&mut f, "D", "010000");
    let r = run_c1(&f);
    let (az, ax, bz, bx) = (-8.63, 15.46, -11.37, 35.45);
    assert!((r.reactions["A"][DZ] / az - 1.0).abs() < 0.1);
    assert!((r.reactions["A"][DX] / ax - 1.0).abs() < 0.05);
    assert!((r.reactions["B"][DZ] / bz - 1.0).abs() < 0.7);
    assert!((r.reactions["B"][DX] / bx - 1.0).abs() < 0.05);
}

// ---- test_continuous_beam.py ----

/// test_continuous_beam.py::test_3_support_beam_moments
#[test]
fn three_support_beam_moments() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 120.0, 0.0, 0.0);
    node(&mut b, "N3", 240.0, 0.0, 0.0);
    mat(&mut b, "Material", 29000.0, 7700.0, 0.3, 0.001);
    sec(&mut b, "Section", 20.0, 100.0, 150.0, 250.0);
    mem(&mut b, "M1", "N1", "N3", "Material", "Section");
    sup(&mut b, "N1", "111110");
    sup(&mut b, "N2", "010000");
    sup(&mut b, "N3", "010000");
    dist(&mut b, "M1", LoadDir::Fy, -10.0, -10.0, Some((0.0, 240.0)), "D");
    combo(&mut b, "1.0D", &[("D", 1.0)], &[]);
    let (res, _) = run(&b, "1.0D");
    let v = view(&res, "1.0D", "M1");
    // math.isclose default relative tolerance 1e-9.
    near(v.max_moment(Axis::Z), 18000.0, 0.0);
    let arr = v.moment_array(Axis::Z, 11);
    near(arr.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max), 18000.0, 0.0);
}

/// test_continuous_beam.py::test_2_support_beam_moments (overhang, E = G = A = I = 1)
#[test]
fn two_support_beam_moments() {
    let mut m = model();
    m.materials.insert("default".into(), Material { e: 1.0, g: 1.0, nu: 1.0, weight_density: 1.0, fy: Some(1.0) });
    sec(&mut m, "default", 1.0, 1.0, 1.0, 1.0);
    node(&mut m, "0", 0.0, 0.0, 0.0);
    node(&mut m, "1", 10.0, 0.0, 0.0);
    node(&mut m, "2", 13.0, 0.0, 0.0);
    sup(&mut m, "0", "111110");
    sup(&mut m, "1", "010000");
    mem(&mut m, "M0", "0", "2", "default", "default");
    dist(&mut m, "M0", LoadDir::Fy, -10.0, -10.0, Some((0.0, 13.0)), "load");
    combo(&mut m, "combo", &[("load", 1.0)], &[]);
    // check_statics=True
    let (res, _) = run_with(&m, &Settings { statics_is_error: true, ..Settings::default() }, "combo");
    let v = view(&res, "combo", "M0");
    let (w, l, a) = (-10.0_f64, 10.0_f64, 3.0_f64);
    let analytic_min = (w * (l + a).powi(2) * (l - a).powi(2)) / (8.0 * l * l);
    let analytic_max = -w * a * a / 2.0;
    near(v.min_moment(Axis::Z), analytic_min, 0.0);
    // PyNite only prints a mismatch here instead of failing; ours agrees.
    near(v.max_moment(Axis::Z), analytic_max, 0.0);
}

// ---- test_end_releases.py ----

/// test_end_releases.py::Test_End_Release::test_end_release_Rz
#[test]
fn end_release_rz() {
    let mut m = model();
    mat(&mut m, "Steel", 29000.0, 11200.0, 0.3, 0.490 / 12f64.powi(3));
    sec(&mut m, "ColumnSection", 10.0, 100.0, 150.0, 250.0);
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 120.0, 0.0, 0.0);
    sup(&mut m, "N1", "111111");
    sup(&mut m, "N2", "111111");
    mem(&mut m, "M1", "N1", "N2", "Steel", "ColumnSection");
    rel(&mut m, "M1", &[5, 11]);
    dist(&mut m, "M1", LoadDir::Fy, -0.5, -0.5, None, DEFAULT_CASE);
    let (res, _) = run(&m, "Combo 1");
    // assertAlmostEqual: 7 places.
    near_abs(view(&res, "Combo 1", "M1").min_moment(Axis::Z), -0.5 * 120.0 * 120.0 / 8.0, 5e-8);
}

// ---- test_instability.py ----

fn hinge_mechanism() -> Model {
    let mut m = model();
    sec(&mut m, "W10x33", 0.006264504, 0.000015234, 0.0000712, 0.000000241);
    mat(&mut m, "steel", 200000000.0, 77000000.0, 0.3, 77.0);
    node(&mut m, "n1", 0.0, 0.0, 0.0);
    node(&mut m, "n2", 1.0, 0.0, 0.0);
    node(&mut m, "n3", 2.0, 0.0, 0.0);
    mem(&mut m, "m1", "n1", "n2", "steel", "W10x33");
    mem(&mut m, "m2", "n2", "n3", "steel", "W10x33");
    sup(&mut m, "n1", "111110");
    sup(&mut m, "n3", "011110");
    dist(&mut m, "m1", LoadDir::Fy, 10.0, 10.0, None, DEFAULT_CASE);
    dist(&mut m, "m2", LoadDir::Fy, 10.0, 10.0, None, DEFAULT_CASE);
    rel(&mut m, "m2", &[5]);
    m
}

fn propped_cantilever() -> Model {
    let mut m = model();
    node(&mut m, "n1", 0.0, 0.0, 0.0);
    node(&mut m, "n2", 10.0, 0.0, 0.0);
    mat(&mut m, "steel", 29000.0, 11200.0, 0.3, 0.284);
    sec(&mut m, "S", 10.0, 100.0, 150.0, 250.0);
    mem(&mut m, "m", "n1", "n2", "steel", "S");
    sup(&mut m, "n1", "111111");
    sup(&mut m, "n2", "011000");
    dist(&mut m, "m", LoadDir::Fy, -1.0, -1.0, None, DEFAULT_CASE);
    m
}

/// test_instability.py::TestInstabilityDetection::test_hinge_mechanism_raises_sparse and
/// ::test_hinge_mechanism_raises_dense (one Rust solver; one test).
#[test]
fn hinge_mechanism_is_unstable() {
    assert_unstable(&hinge_mechanism());
}

/// test_instability.py::TestInstabilityDetection::test_unsupported_member_raises
#[test]
fn unsupported_member_is_unstable() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 0.0, 1.0, 0.0);
    mat(&mut m, "Steel", 29000.0, 11400.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut m, "Section", 10.0, 100.0, 150.0, 250.0);
    mem(&mut m, "M1", "N1", "N2", "Steel", "Section");
    assert_unstable(&m);
}

/// test_instability.py::TestInstabilityDetection::test_unsupported_frame_raises
#[test]
fn unsupported_frame_is_unstable() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 0.0, 144.0, 0.0);
    node(&mut m, "N3", 180.0, 144.0, 0.0);
    node(&mut m, "N4", 180.0, 0.0, 0.0);
    mat(&mut m, "Steel", 29000.0, 11400.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut m, "Section", 10.0, 100.0, 150.0, 250.0);
    sec(&mut m, "Section2", 15.0, 100.0, 250.0, 250.0);
    mem(&mut m, "M1", "N1", "N2", "Steel", "Section");
    mem(&mut m, "M2", "N4", "N3", "Steel", "Section");
    mem(&mut m, "M3", "N2", "N3", "Steel", "Section2");
    nload(&mut m, "N2", DX, 50.0);
    assert_unstable(&m);
}

/// test_instability.py::TestInstabilityDetection::test_stable_model_still_solves
#[test]
fn stable_model_still_solves() {
    let r = run_c1(&propped_cantilever());
    near_abs(r.reactions["n1"][DY], 6.25, 5e-5);
}

/// test_instability.py::TestInstabilityDetection::test_zero_rhs_nonzero_solution_is_unstable: PyNite
/// patches its solver to return a nonzero answer for a zero load. Here the same intent: a mechanism
/// with no load at all is still reported as unstable, never "solved" with zeros.
#[test]
fn mechanism_without_loads_is_unstable() {
    let mut m = hinge_mechanism();
    m.member_dist_loads.clear();
    assert_unstable(&m);
}

// ---- test_loads.py ----

/// test_loads.py::TestLoads::test_member_self_weight. PyNite looks at `DistLoads[0][1]` (0.034, the
/// W14x34 weight per length); the equivalent here is the total load the supports carry: with factor
/// +1 in FY the member pushes +FY by w L, so the FY reactions sum to -w L with w = 0.490 * 10/144.
#[test]
fn member_self_weight() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 15.0, 0.0, 0.0);
    node(&mut m, "N3", 30.0, 0.0, 0.0);
    mat(&mut m, "Steel", 29000.0 * 144.0, 11200.0 * 144.0, 0.3, 0.490);
    sec(&mut m, "Section", 10.0 / 144.0, 23.3 / 12f64.powi(4), 340.0 / 12f64.powi(4), 0.569 / 12f64.powi(4));
    mem(&mut m, "M1", "N1", "N3", "Steel", "Section");
    sup(&mut m, "N1", "111100");
    sup(&mut m, "N2", "011000");
    sup(&mut m, "N3", "011000");
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: 1.0, case: "D".into() });
    combo(&mut m, "D", &[("D", 1.0)], &[]);
    let (_, r) = run(&m, "D");
    let w: f64 = 0.490 * 10.0 / 144.0;
    assert!((w - 0.034).abs() < 5e-5, "PyNite's own assertion: 0.034 to 4 places");
    let total: f64 = r.reactions.values().map(|v| v[DY]).sum();
    near_abs(total, -w * 30.0, 1e-9);
}

/// test_loads.py::TestLoads::test_member_self_weight_local_direction: a local direction is refused.
/// `GlobalDir` has no local variants, so the refusal is the type (and the decoder).
#[test]
fn member_self_weight_local_direction() {
    for d in ["Fx", "Fy", "Fz"] {
        let j = format!(r#"{{"dir":"{d}","factor":1.0}}"#);
        assert!(serde_json::from_str::<SelfWeight>(&j).is_err(), "{d}");
    }
    for d in ["FX", "FY", "FZ"] {
        let j = format!(r#"{{"dir":"{d}","factor":1.0}}"#);
        assert!(serde_json::from_str::<SelfWeight>(&j).is_ok(), "{d}");
    }
}

/// test_loads.py::TestLoads::test_axial_distributed_load (N and m)
#[test]
fn axial_distributed_load() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 5.0, 0.0, 0.0);
    mat(&mut b, "Mat1", 2.1e11, 1.0, 0.3, 1.0);
    sec(&mut b, "Section", 0.15, 0.001125, 0.003125, 1.0);
    mem(&mut b, "M1", "N1", "N2", "Mat1", "Section");
    sup(&mut b, "N1", "111111");
    sup(&mut b, "N2", "111011");
    dist(&mut b, "M1", LoadDir::Fx, 10.0, 10.0, Some((0.0, 5.0)), DEFAULT_CASE);
    let r = run_c1(&b);
    for n in ["N1", "N2"] {
        ratio(r.reactions[n][DX], -25.0, 2);
    }
}

/// test_loads.py::TestLoads::test_dist_load_zero_length_rejected
#[test]
fn dist_load_zero_length_rejected() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 10.0, 0.0, 0.0);
    mat(&mut m, "Steel", 29000.0 * 144.0, 11200.0 * 144.0, 0.3, 0.490);
    sec(&mut m, "Section", 10.0 / 144.0, 23.3 / 12f64.powi(4), 340.0 / 12f64.powi(4), 0.569 / 12f64.powi(4));
    mem(&mut m, "M1", "N1", "N2", "Steel", "Section");
    for span in [(5.0, 5.0), (6.0, 5.0)] {
        let mut bad = m.clone();
        dist(&mut bad, "M1", LoadDir::Fy, -1.0, -2.0, Some(span), DEFAULT_CASE);
        assert!(matches!(bad.validate(), Err(StructError::Invalid { .. })), "{span:?}");
    }
    let mut ok = m.clone();
    dist(&mut ok, "M1", LoadDir::Fy, -1.0, -2.0, Some((2.0, 8.0)), DEFAULT_CASE);
    assert_eq!(ok.validate(), Ok(()));
}

// ---- test_member_internal_results.py ----

/// test_member_internal_results.py::test_beam_internal_forces (kip and foot; mid-span node splits M1)
#[test]
fn beam_internal_forces() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 10.0, 0.0, 0.0);
    sup(&mut b, "N1", "111100");
    sup(&mut b, "N2", "111100");
    let (j, iy, iz, a) = (400.0 / 12f64.powi(4), 200.0 / 12f64.powi(4), 200.0 / 12f64.powi(4), 12.0 / 144.0);
    sec(&mut b, "Section", a, iy, iz, j);
    let e = 29000.0 * 144.0;
    mat(&mut b, "Steel", e, 11200.0 * 144.0, 0.3, 0.490);
    mem(&mut b, "M1", "N1", "N2", "Steel", "Section");
    node(&mut b, "N3", 5.0, 0.0, 0.0);
    for (dir, w, case) in [(LoadDir::FY, -0.5, "D"), (LoadDir::FY, -0.75, "L"), (LoadDir::FZ, -0.5, "D"), (LoadDir::FZ, -0.75, "L")] {
        dist(&mut b, "M1", dir, w, w, None, case);
    }
    combo(&mut b, "D", &[("D", 1.0)], &["blc"]);
    combo(&mut b, "L", &[("L", 1.0)], &["blc"]);
    combo(&mut b, "1.2D + 1.6L", &[("D", 1.2), ("L", 1.6)], &["strength"]);
    let res = analyze(&b, &Settings::default()).unwrap();
    assert!(res.combos.values().all(|o| matches!(o, ComboOutcome::Solved(_))));
    let v = view(&res, "D", "M1");
    let t = 0.01;
    for (dir, x, want) in
        [(Axis::Y, 0.0, 2.5), (Axis::Z, 0.0, 2.5), (Axis::Y, 10.0, -2.5), (Axis::Z, 10.0, -2.5), (Axis::Y, 5.0, 0.0), (Axis::Z, 5.0, 0.0)]
    {
        near(v.shear(dir, x), want, t);
    }
    near(v.max_shear(Axis::Y), 2.5, t);
    near(v.max_shear(Axis::Z), 2.5, t);
    near(v.min_shear(Axis::Y), -2.5, t);
    near(v.min_shear(Axis::Z), -2.5, t);

    // Envelope over the 'strength' combinations (PyNite's `['strength']` tag argument).
    let strength = analyze(&b, &Settings { combo_tags: Some(vec!["strength".into()]), ..Settings::default() }).unwrap();
    let names: Vec<&String> = strength.combos.keys().collect();
    assert_eq!(names, ["1.2D + 1.6L"]);
    let env = |f: &dyn Fn(&MemberView) -> f64, max: bool| {
        let mut best: Option<(f64, String)> = None;
        for n in &names {
            let val = f(&view(&strength, n, "M1"));
            if best.as_ref().is_none_or(|(bv, _)| if max { val > *bv } else { val < *bv }) {
                best = Some((val, n.to_string()));
            }
        }
        best.unwrap()
    };
    let (v1, c1) = env(&|m| m.max_shear(Axis::Y), true);
    near(v1, 9.0, t);
    assert_eq!(c1, "1.2D + 1.6L");
    let (v2, c2) = env(&|m| m.min_shear(Axis::Z), false);
    near(v2, -9.0, t);
    assert_eq!(c2, "1.2D + 1.6L");

    let m2 = 2.0;
    near(v.moment(Axis::Z, 0.0), 0.0, m2);
    near(v.moment(Axis::Y, 0.0), 0.0, m2);
    near(v.moment(Axis::Z, 5.0), -6.25, m2);
    near(v.moment(Axis::Y, 5.0), -6.25, m2);
    near(v.moment(Axis::Z, 10.0), 0.0, m2);
    near(v.moment(Axis::Y, 10.0), 0.0, m2);
    near(v.min_moment(Axis::Z), -6.25, m2);
    near(v.min_moment(Axis::Y), -6.25, m2);
    near(v.max_moment(Axis::Z), 0.0, m2);
    near(v.max_moment(Axis::Y), 0.0, m2);
    let (m3, c3) = env(&|m| m.min_moment(Axis::Z), false);
    near(m3, -22.5, m2);
    assert_eq!(c3, "1.2D + 1.6L");
    near(env(&|m| m.max_moment(Axis::Y), true).0, 0.0, m2);

    // Deflections, in inches (x 12), abs_tol 1e-5.
    let d = 1e-5;
    let mid = |w: f64, i: f64| 5.0 * w * 10f64.powi(4) / (384.0 * e * i) * 12.0;
    near(v.deflection(Axis::Y, 0.0) * 12.0, 0.0, d);
    near(v.deflection(Axis::Z, 0.0) * 12.0, 0.0, d);
    near(v.deflection(Axis::Z, 5.0) * 12.0, mid(-0.5, iz), d);
    near(v.deflection(Axis::Y, 5.0) * 12.0, mid(-0.5, iy), d);
    near(v.deflection(Axis::Y, 10.0) * 12.0, 0.0, d);
    near(v.deflection(Axis::Z, 10.0) * 12.0, 0.0, d);
    near(v.max_deflection(Axis::Y) * 12.0, 0.0, d);
    near(v.max_deflection(Axis::Z) * 12.0, 0.0, d);
    near(v.min_deflection(Axis::Z) * 12.0, mid(-0.5, iz), d);
    near(v.min_deflection(Axis::Y) * 12.0, mid(-0.5, iy), d);
    let (dz, cz) = env(&|m| m.min_deflection(Axis::Z), false);
    near(dz * 12.0, mid(-1.8, iz), d);
    assert_eq!(cz, "1.2D + 1.6L");
    let (dy, cy) = env(&|m| m.min_deflection(Axis::Y), false);
    near(dy * 12.0, mid(-1.8, iy), d);
    assert_eq!(cy, "1.2D + 1.6L");
}

// ---- test_member_rotation.py ----

/// test_member_rotation.py::test_beam_rotation (45 degrees about the member axis)
#[test]
fn beam_rotation() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 10.0, 0.0, 0.0);
    sup(&mut b, "N1", "111100");
    sup(&mut b, "N2", "011000");
    b.materials.insert("Steel".into(), Material { e: 29000.0 / 144.0, g: 11200.0 / 144.0, nu: 0.3, weight_density: 0.490, fy: Some(60.0) });
    sec(&mut b, "W12x26", 7.65 / 144.0, 17.3 / 12f64.powi(4), 204.0 / 12f64.powi(4), 0.3 / 12f64.powi(4));
    mem(&mut b, "M1", "N1", "N2", "Steel", "W12x26").rotation_deg = 45.0;
    dist(&mut b, "M1", LoadDir::FY, -2.0, -2.0, None, DEFAULT_CASE);
    let (res, _) = run(&b, "Combo 1");
    let v = view(&res, "Combo 1", "M1");
    // pytest.approx(0.0, rel=1e-2) is an absolute 1e-12 around zero.
    near_abs(v.max_moment(Axis::Z), 0.0, 1e-12);
    ratio(v.min_moment(Axis::Z), -17.677, 2);
    ratio(v.max_moment(Axis::Y), 17.677, 2);
    near_abs(v.min_moment(Axis::Y), 0.0, 1e-12);
}

/// test_member_rotation.py::test_column_rotation (vertical member, 90 degrees)
#[test]
fn column_rotation() {
    let mut m = model();
    mat(&mut m, "Steel", 29000.0, 11200.0, 0.3, 0.0002836);
    sec(&mut m, "W14x90", 26.5, 362.0, 999.0, 6.14);
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 0.0, 10.0, 0.0);
    mem(&mut m, "M2", "N1", "N2", "Steel", "W14x90").rotation_deg = 90.0;
    sup(&mut m, "N1", "111010");
    sup(&mut m, "N2", "111000");
    combo(&mut m, "Combo 1", &[("Default", 1.0)], &[]);
    pt(&mut m, "M2", LoadDir::FZ, -1.0, 5.0, "Default");
    let (res, _) = run(&m, "Combo 1");
    let v = view(&res, "Combo 1", "M2");
    // round(x, 10) == value
    near_abs(v.moment(Axis::Z, 5.0), -2.5, 5e-11);
    near_abs(v.moment(Axis::Y, 5.0), 0.0, 5e-11);
}

// ---- test_sloped_beam.py ----

/// test_sloped_beam.py::Test_2D_Frame::test_sloped_beam, with `analyze_PDelta` as in PyNite.
#[test]
fn sloped_beam() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 10.0, 10.0, 0.0);
    sup(&mut b, "N1", "111111");
    sup(&mut b, "N2", "111111");
    mat(&mut b, "Steel", 29000.0 * 144.0, 11200.0 * 144.0, 0.3, 490.0 / 1000.0);
    sec(&mut b, "Section", 12.0 / 144.0, 200.0 / 12f64.powi(4), 200.0 / 12f64.powi(4), 400.0 / 12f64.powi(4));
    mem(&mut b, "M1", "N1", "N2", "Steel", "Section");
    rel(&mut b, "M1", &[4, 5, 10, 11]);
    let l = (10.0_f64 * 10.0 + 10.0 * 10.0).sqrt();
    pt(&mut b, "M1", LoadDir::FY, -5.0, l / 3.0, "D");
    pt(&mut b, "M1", LoadDir::FY, -5.0, 2.0 * l / 3.0, "D");
    combo(&mut b, "1.4D", &[("D", 1.4)], &[]);
    let (_, r) = run_with(&b, &Settings { p_delta: true, ..Settings::default() }, "1.4D");
    assert!(r.p_delta);
    ratio(r.reactions["N1"][DY], 1.4 * 5.0, 2);
    ratio(r.reactions["N2"][DY], 1.4 * 5.0, 2);
}

// ---- test_spring_support.py ----

/// test_spring_support.py::Test_Spring_Supports::test_beam_on_elastic_foundation (McGuire 4.15).
/// The springs are one-way ('-'), as in PyNite. Under this load none of them lifts off, so the
/// result takes one iteration and the numbers are PyNite's.
#[test]
fn beam_on_elastic_foundation() {
    let mut m = model();
    for i in 0..17 {
        let n = format!("N{}", i + 1);
        node(&mut m, &n, i as f64 * 15.0, 0.0, 0.0);
        if i == 0 || i == 16 {
            sup(&mut m, &n, "111100");
        } else {
            m.support_springs.push(SupportSpring { node: n, dof: DY, k: 22.5, direction: SpringDirection::Minus });
        }
    }
    mat(&mut m, "Steel", 29000.0, 11200.0, 0.3, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut m, "Section", 10.3, 42.6, 128.5, 0.769);
    for i in 0..16 {
        mem(&mut m, &format!("M{}", i + 1), &format!("N{}", i + 1), &format!("N{}", i + 2), "Steel", "Section");
    }
    nload(&mut m, "N9", DY, -40.0);
    let (res, r) = run(&m, "Combo 1");
    assert_eq!(r.iterations, 1);
    let v = view(&res, "Combo 1", "M8");
    // PyNite's assertions are one-sided (`ratio - 1 < 0.05`); two-sided here.
    // PyNite 3.2.1 itself gives -0.24626760455303573 and -546.6373040340341 (no spring lifts off).
    ratio(r.displacements["N9"][DY], -0.24626760455303573, 8);
    ratio(v.min_moment(Axis::Z), -546.6373040340341, 8);
    assert!((r.displacements["N9"][DY] / -0.238 - 1.0).abs() < 0.05, "{}", r.displacements["N9"][DY]);
    assert!((-v.min_moment(Axis::Z) / 547.0 - 1.0).abs() < 0.05, "{}", v.min_moment(Axis::Z));
}

// ---- test_support_settlement.py ----

/// test_support_settlement.py::Test_Support_Settlement::test_support_settlement (Kassimali 13.14)
#[test]
fn support_settlement() {
    let mut b = model();
    for (n, x) in [("A", 0.0), ("B", 240.0), ("C", 480.0), ("D", 720.0)] {
        node(&mut b, n, x, 0.0, 0.0);
    }
    mat(&mut b, "Steel", 29000.0, 11200.0, 0.3, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut b, "Section", 20.0, 1000.0, 7800.0, 8800.0);
    mem(&mut b, "AB", "A", "B", "Steel", "Section");
    mem(&mut b, "BC", "B", "C", "Steel", "Section");
    mem(&mut b, "CD", "C", "D", "Steel", "Section");
    sup(&mut b, "A", "111100");
    for n in ["B", "C", "D"] {
        sup(&mut b, n, "011000");
    }
    for mname in ["AB", "BC", "CD"] {
        dist(&mut b, mname, LoadDir::Fy, -2.0 / 12.0, -2.0 / 12.0, None, DEFAULT_CASE);
    }
    for (n, v) in [("B", -5.0 / 8.0), ("C", -1.5), ("D", -0.75)] {
        b.enforced.push(Enforced { node: n.into(), dof: DY, value: v });
    }
    let r = run_c1(&b);
    for (n, text) in [("A", -1.098), ("B", 122.373), ("C", -61.451), ("D", 60.176)] {
        assert!((r.reactions[n][DY] / text - 1.0).abs() < 0.076, "{n}: {}", r.reactions[n][DY]);
    }
}

// ---- test_torsion.py ----

/// test_torsion.py::Test_End_Release::test_member_torque_load
#[test]
fn member_torque_load() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 168.0, 0.0, 0.0);
    mat(&mut m, "Steel", 29000.0, 11400.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut m, "Section", 20.0, 100.0, 150.0, 250.0);
    mem(&mut m, "M1", "N1", "N2", "Steel", "Section");
    sup(&mut m, "N1", "011111");
    sup(&mut m, "N2", "111111");
    pt(&mut m, "M1", LoadDir::Mx, 5.0, 36.0, DEFAULT_CASE);
    pt(&mut m, "M1", LoadDir::Mx, 10.0, 132.0, DEFAULT_CASE);
    let (res, r) = run_with(&m, &Settings { statics_is_error: true, ..Settings::default() }, "Combo 1");
    near_abs(r.reactions["N1"][MXD], -6.07, 5e-3);
    near_abs(r.reactions["N2"][MXD], -8.93, 5e-3);
    let v = view(&res, "Combo 1", "M1");
    near_abs(v.max_torque(), 8.93, 5e-3);
    near_abs(v.min_torque(), -6.07, 5e-3);
}

// ---- test_unstable_structure.py ----

/// test_unstable_structure.py::Test_Unstable::test_unstable_supports
#[test]
fn unstable_supports() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 0.0, 144.0, 0.0);
    node(&mut m, "N3", 180.0, 144.0, 0.0);
    node(&mut m, "N4", 180.0, 0.0, 0.0);
    mat(&mut m, "Steel", 29000.0, 11400.0, 0.5, 490.0 / 1000.0 / 12f64.powi(3));
    sec(&mut m, "Section", 10.0, 100.0, 150.0, 250.0);
    mem(&mut m, "M1", "N1", "N2", "Steel", "Section");
    mem(&mut m, "M2", "N4", "N3", "Steel", "Section");
    sec(&mut m, "Section2", 15.0, 100.0, 250.0, 250.0);
    mem(&mut m, "M3", "N2", "N3", "Steel", "Section2");
    rel(&mut m, "M1", &[2]);
    rel(&mut m, "M2", &[2]);
    sup(&mut m, "N1", "000001");
    sup(&mut m, "N4", "000001");
    nload(&mut m, "N2", DX, 50.0);
    assert_unstable(&m);
}

// ---- test_reanalysis.py ----

/// test_reanalysis.py::Test_2D_Frame::test_reanalysis: analyse, soften Iz to 35 %, analyse again.
/// PyNite only asserts the deflections differ; deflection scales with 1/Iz exactly here, so the
/// ratio is checked as well.
#[test]
fn reanalysis() {
    let mut b = model();
    node(&mut b, "N1", 0.0, 0.0, 0.0);
    node(&mut b, "N2", 360.0, 0.0, 0.0);
    node(&mut b, "N3", 720.0, 0.0, 0.0);
    sup(&mut b, "N1", "111100");
    sup(&mut b, "N2", "111000");
    sup(&mut b, "N3", "111000");
    let iz = 24.0 * 30.0_f64.powi(2) / 12.0;
    let iy = 30.0 * 24.0_f64.powi(3) / 12.0;
    sec(&mut b, "Section", 24.0 * 30.0, iy, iz, iz + iy);
    let e = 57.0 * 4500.0_f64.sqrt();
    mat(&mut b, "Concrete", e, 0.4 * e, 0.17, 0.150 / 144.0);
    mem(&mut b, "M1", "N1", "N3", "Concrete", "Section");
    let w = -0.100 * (10.0 * 12.0);
    dist(&mut b, "M1", LoadDir::FY, w, w, None, DEFAULT_CASE);

    let (res, _) = run(&b, "Combo 1");
    let d1 = view(&res, "Combo 1", "M1").min_deflection(Axis::Y);
    b.sections.get_mut("Section").unwrap().iz = 0.35 * iz;
    let (res, _) = run(&b, "Combo 1");
    let d2 = view(&res, "Combo 1", "M1").min_deflection(Axis::Y);
    assert!((d1 / d2 - 1.0).abs() >= 5e-4, "assertNotAlmostEqual(d1/d2, 1, 3): {d1} {d2}");
    assert!((d1 / d2 - 0.35).abs() < 1e-9, "{d1} {d2}");
}

// ---- test_TC_analysis.py ----

/// The braced frame of test_TC_analysis.py (kip and ft); PyNite's names and numbers.
fn tc_frame() -> Model {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 15.0, 0.0, 0.0);
    node(&mut m, "N3", 0.0, 15.0, 0.0);
    node(&mut m, "N4", 15.0, 15.0, 0.0);
    let e = 29000.0 / 144.0;
    mat(&mut m, "Steel", e, 0.4 * e, 0.17, 150.0 / 1000.0);
    let f4 = 12f64.powi(4);
    sec(&mut m, "W12x26", 7.62 / 144.0, 17.3 / f4, 204.0 / f4, 0.300 / f4);
    sec(&mut m, "W10x33", 9.71 / 144.0, 36.6 / f4, 171.0 / f4, 0.583 / f4);
    sec(&mut m, "L4x4x5/16", 2.40 / 144.0, 3.67 / f4, 3.67 / f4, 0.0832 / f4);
    mem(&mut m, "C1", "N1", "N3", "Steel", "W10x33");
    mem(&mut m, "C2", "N2", "N4", "Steel", "W10x33");
    mem(&mut m, "B1", "N3", "N4", "Steel", "W12x26");
    mem(&mut m, "Br1", "N1", "N4", "Steel", "L4x4x5/16").kind = Behaviour::TensionOnly;
    mem(&mut m, "Br2", "N2", "N3", "Steel", "L4x4x5/16").kind = Behaviour::TensionOnly;
    // Ry and Rz at the i-ends; both ends of the beam and the braces.
    rel(&mut m, "C1", &[4, 5]);
    rel(&mut m, "C2", &[4, 5]);
    rel(&mut m, "B1", &[4, 5, 10, 11]);
    rel(&mut m, "Br1", &[4, 5, 10, 11]);
    rel(&mut m, "Br2", &[4, 5, 10, 11]);
    sup(&mut m, "N1", "111111");
    sup(&mut m, "N2", "111111");
    sup(&mut m, "N3", "001000");
    sup(&mut m, "N4", "001000");
    dist(&mut m, "B1", LoadDir::Fy, -0.6, -0.6, None, "D");
    dist(&mut m, "B1", LoadDir::Fy, -1.5, -1.5, None, "L");
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: -1.0, case: "D".into() });
    m.node_loads.push(NodeLoad { node: "N3".into(), dof: DX, p: 20.0, case: "E".into() });
    combo(&mut m, "1.4D", &[("D", 1.4)], &[]);
    combo(&mut m, "1.2D + 1.6L", &[("D", 1.2), ("L", 1.6)], &[]);
    combo(&mut m, "1.2D + 1.0E + 1.0L", &[("D", 1.2), ("E", 1.0), ("L", 1.0)], &[]);
    m
}

fn tc_solved<'a>(res: &'a Results, name: &str) -> &'a ComboResults {
    match &res.combos[name] {
        ComboOutcome::Solved(r) => r,
        other => panic!("{name}: {other:?}"),
    }
}

fn tc_len(m: &Model, a: &str, b: &str) -> f64 {
    let (a, b) = (&m.nodes[a], &m.nodes[b]);
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
}

/// Vertical equilibrium of `combo`, which includes the self weight of the slack braces.
fn tc_check_vertical(res: &Results, m: &Model, combo: &str) {
    let total_self_weight: f64 = m.members.values().map(|mb| 150.0 / 1000.0 * m.sections[&mb.section].a * tc_len(m, &mb.i, &mb.j)).sum();
    let dead = 0.6 * 15.0 + total_self_weight;
    let live = 1.5 * 15.0;
    let want = match combo {
        "1.4D" => 1.4 * dead,
        "1.2D + 1.6L" => 1.2 * dead + 1.6 * live,
        _ => 1.2 * dead + live,
    };
    let r = tc_solved(res, combo);
    near(r.reactions["N1"][DY] + r.reactions["N2"][DY], want, 0.0);
}

/// An inactive brace has no stiffness, so its end forces are just its fixed-end reactions from
/// self weight; it is pinned at both ends, and its deflection is a straight line between its nodes.
fn tc_check_inactive_brace(res: &Results, m: &Model, name: &str, combo_name: &str) {
    let r = tc_solved(res, combo_name);
    assert!(r.inactive_members.contains(&name.to_string()), "{name} should be inactive for {combo_name}");
    // Local axes of the braces (PyNite's rule): Br1 x = (1,1,0)/√2, y = (-1,1,0)/√2, z = +Z;
    // Br2 x = (-1,1,0)/√2, y = (1,1,0)/√2, z = -Z.
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let (x, y, z, i, j) = match name {
        "Br1" => ([s, s, 0.0], [-s, s, 0.0], [0.0, 0.0, 1.0], "N1", "N4"),
        _ => ([-s, s, 0.0], [s, s, 0.0], [0.0, 0.0, -1.0], "N2", "N3"),
    };
    // Fixed-end reactions of the self weight (factor of D in the combination), pinned both ends:
    // i-end force = -w L / 2 along local x and y; the moments are released.
    let q = 150.0 / 1000.0 * 2.40 / 144.0;
    let l = tc_len(m, "N1", "N4");
    let dfac = if combo_name == "1.4D" { 1.4 } else { 1.2 };
    let w = [-q * dfac * x[1], -q * dfac * y[1]];
    let (fer_x, fer_y, fer_mz) = (-w[0] * l / 2.0, -w[1] * l / 2.0, 0.0);
    let v = view(res, combo_name, name);
    near(v.shear_array(Axis::Y, 5)[0].1, fer_y, 0.0);
    near(v.moment_array(Axis::Z, 5)[0].1, fer_mz, 1e-9);
    near(v.axial_array(5)[0].1, fer_x, 0.0);
    near(v.moment_array(Axis::Z, 5).last().unwrap().1, 0.0, 1e-9);
    let dot = |a: [f64; 3], u: &[f64; 6]| a[0] * u[0] + a[1] * u[1] + a[2] * u[2];
    for (dir, ax) in [(Axis::X, x), (Axis::Y, y), (Axis::Z, z)] {
        let (di, dj) = (dot(ax, &r.displacements[i]), dot(ax, &r.displacements[j]));
        for (k, (_, got)) in v.deflection_array(dir, 5).iter().enumerate().take(5) {
            near(*got, di + (dj - di) * k as f64 / 4.0, 1e-12);
        }
    }
}

/// test_TC_analysis.py::test_tc_braced_frame. Both braces start active; under the lateral load only
/// Br1 stays in tension. Under the gravity-only combinations PyNite's model has both braces go
/// slack, which leaves a four-bar linkage (pinned column bases, beam hinged at both ends): PyNite
/// solves that singular matrix and passes on round-off alone, SolidCraft names the free motion and
/// reports the combination as unstable (the braces' results are checked in
/// `tc_braced_frame_slack_braces`, where N4 is held in X).
#[test]
fn tc_braced_frame() {
    let m = tc_frame();
    let res = analyze(&m, &Settings::default()).unwrap();
    for name in ["1.4D", "1.2D + 1.6L"] {
        let ComboOutcome::Failed(StructError::Unstable { motions }) = &res.combos[name] else { panic!("{name}: {:?}", res.combos[name]) };
        assert_eq!(motions.len(), 1, "{motions:?}");
        assert_eq!(motions[0].nodes, ["N3", "N4"]);
    }
    let lateral = "1.2D + 1.0E + 1.0L";
    tc_check_vertical(&res, &m, lateral);
    assert!(!tc_solved(&res, lateral).inactive_members.contains(&"Br1".to_string()), "Br1 should be active for the lateral load combination");
    tc_check_inactive_brace(&res, &m, "Br2", lateral);
    // PyNite 3.2.1's own displacements for the lateral combination (not among its assertions).
    let r = tc_solved(&res, lateral);
    for (n, dof, want) in [
        ("N3", DX, 321.65146633668365),
        ("N3", DY, -18.60594308105725),
        ("N3", RZ, -21.443431089112238),
        ("N4", DX, 293.500502448549),
        ("N4", DY, -40.697636678131005),
        ("N4", RZ, -19.566700163236597),
    ] {
        ratio(r.displacements[n][dof], want, 9);
    }
    assert_eq!(r.inactive_members, ["Br2"]);
}

/// The same frame with N4 held in X, so that slack braces do not make a mechanism: PyNite's
/// assertions for the gravity combinations, where both braces are inactive.
#[test]
fn tc_braced_frame_slack_braces() {
    let mut m = tc_frame();
    sup(&mut m, "N4", "101000");
    let res = analyze(&m, &Settings::default()).unwrap();
    for name in ["1.4D", "1.2D + 1.6L"] {
        tc_check_vertical(&res, &m, name);
        tc_check_inactive_brace(&res, &m, "Br1", name);
        tc_check_inactive_brace(&res, &m, "Br2", name);
        assert_eq!(tc_solved(&res, name).iterations, 2);
    }
}

// ---- test_springs.py ----

/// test_springs.py::test_spring_elements (Logan 2.1, lb and in): three springs in series.
#[test]
fn spring_elements() {
    let mut m = model();
    for (n, x) in [("1", 0.0), ("2", 30.0), ("3", 10.0), ("4", 20.0)] {
        node(&mut m, n, x, 0.0, 0.0);
    }
    for (name, i, j, k) in [("S1", "1", "3", 1000.0), ("S2", "3", "4", 2000.0), ("S3", "4", "2", 3000.0)] {
        m.springs.insert(name.into(), Spring { i: i.into(), j: j.into(), k, kind: Behaviour::Both });
    }
    sup(&mut m, "1", "111111");
    sup(&mut m, "2", "111111");
    sup(&mut m, "3", "011111");
    sup(&mut m, "4", "011111");
    nload(&mut m, "4", DX, 5000.0);
    let r = run_c1(&m);
    // PyNite also compares the global stiffness matrix; that is a unit test in `analysis.rs`.
    near_abs(r.displacements["3"][DX], 10.0 / 11.0, 0.5e-4);
    near_abs(r.displacements["4"][DX], 15.0 / 11.0, 0.5e-4);
    near_abs(r.reactions["1"][DX], -10000.0 / 11.0, 0.5);
    near_abs(r.reactions["2"][DX], -45000.0 / 11.0, 0.5);
}

/// test_springs.py::test_nodal_springs: a node on six support springs; PyNite's assertions are exact.
#[test]
fn nodal_springs() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    for (dof, k) in [(0, 1000.0), (1, 2000.0), (2, 3000.0), (3, 4000.0), (4, 5000.0), (5, 6000.0)] {
        m.support_springs.push(SupportSpring { node: "N1".into(), dof, k, direction: SpringDirection::Both });
        nload(&mut m, "N1", dof, -k);
    }
    let r = analyze(&m, &Settings { statics_is_error: true, ..Settings::default() }).unwrap();
    let Some(ComboOutcome::Solved(r)) = r.combos.get("Combo 1") else { panic!("{:?}", r.combos) };
    for dof in 0..6 {
        assert_eq!(r.displacements["N1"][dof], -1.0, "dof {dof}");
    }
}

// ---- test_reactions.py ----

/// test_reactions.py::test_spring_reactions: a one-way ('-') spring pushed in its own direction
/// reacts with k |d|.
#[test]
fn spring_reactions() {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    nload(&mut m, "N1", DY, -5.0);
    sup(&mut m, "N1", "101111");
    m.support_springs.push(SupportSpring { node: "N1".into(), dof: DY, k: 5.0, direction: SpringDirection::Minus });
    let r = run_c1(&m);
    assert_eq!(r.reactions["N1"][DY], 5.0, "Failed spring reaction test.");
}

// ---- test_AISC_PDelta_benchmarks.py ----
// AISC's benchmark problems for second-order analysis (kip and ft, as in PyNite). PyNite's tolerances.
// The problems are planar. PyNite solves them in 3D, where the W14x48 column is past its weak-axis
// (and, at 450 kip, its warping-free torsional) buckling load, which it does not notice because
// nothing loads those directions; this port refuses that. So the case 1 and case 2 models hold every
// node's out-of-plane translation, out-of-plane rotation and twist, as the planar problems assume.

const P_DELTA: Settings = Settings {
    combo_tags: None,
    statics_is_error: false,
    hold_loose_rotations: false,
    max_iter: MAX_ITER,
    spring_tolerance: 0.0,
    member_tolerance: 0.0,
    p_delta: true,
};

fn steel(m: &mut Model) {
    mat(m, "Steel", 29000.0 * 144.0, 11200.0 * 144.0, 0.3, 0.490);
}

/// test_AISC_benchmark_old: a cantilever column, five pieces, axial P and lateral H at the top.
/// Closed form: M = H L tan(a)/a, y = H L^3/(3EI) 3(tan a - a)/a^3, a = sqrt(P L^2/EI).
#[test]
fn aisc_benchmark_old() {
    let (l, h, p, i) = (20.0, 5.0, 100.0, 100.0 / 12f64.powi(4));
    let mut c = model();
    steel(&mut c);
    sec(&mut c, "BeamSection", 10.0 / 144.0, i, i, 200.0 / 12f64.powi(4));
    for k in 0..6 {
        node(&mut c, &format!("N{}", k + 1), 0.0, k as f64 * l / 5.0, 0.0);
    }
    mem(&mut c, "M1", "N1", "N6", "Steel", "BeamSection");
    sup(&mut c, "N1", "111111");
    nload(&mut c, "N6", DY, -p);
    nload(&mut c, "N6", DX, h);
    let (_, r) = run_with(&c, &P_DELTA, "Combo 1");
    let e = 29000.0 * 144.0;
    let a = (p * l * l / (e * i)).sqrt();
    let m_max = h * l * (a.tan() / a);
    let y_max = h * l.powi(3) / (3.0 * e * i) * (3.0 * (a.tan() - a) / a.powi(3));
    assert!((r.reactions["N1"][RZ] / m_max - 1.0).abs() <= 0.01, "{} vs {m_max}", r.reactions["N1"][RZ]);
    assert!((r.displacements["N6"][DX] / y_max - 1.0).abs() <= 0.01, "{} vs {y_max}", r.displacements["N6"][DX]);
}

fn w14x48(m: &mut Model) {
    sec(m, "ColumnSection", 14.1 / 144.0, 51.4 / 12f64.powi(4), 484.0 / 12f64.powi(4), 1.45 / 12f64.powi(4));
}

/// test_AISC_benchmark_case1: a pinned column with a uniform side load and axial loads 0, 150, 300,
/// 450 kip; AISC's mid-height moment (kip-in) and deflection (in) within 3% and 5%.
#[test]
fn aisc_benchmark_case1() {
    let mut c = model();
    node(&mut c, "N1", 0.0, 0.0, 0.0);
    node(&mut c, "N2", 0.0, 28.0, 0.0);
    node(&mut c, "N4", 0.0, 14.0, 0.0);
    sup(&mut c, "N1", "111110");
    sup(&mut c, "N2", "101110");
    sup(&mut c, "N4", "001110");
    steel(&mut c);
    w14x48(&mut c);
    mem(&mut c, "M1", "N1", "N2", "Steel", "ColumnSection");
    for (k, axial) in [0.0, 150.0, 300.0, 450.0].into_iter().enumerate() {
        let case = format!("P{}", k + 1);
        dist(&mut c, "M1", LoadDir::Fy, -0.200, -0.200, None, &case);
        if axial != 0.0 {
            c.node_loads.push(NodeLoad { node: "N2".into(), dof: DY, p: -axial, case: case.clone() });
        }
        combo(&mut c, &format!("Combo {}", k + 1), &[(case.as_str(), 1.0)], &[]);
    }
    let res = analyze(&c, &P_DELTA).unwrap();
    for (k, (m_want, d_want)) in [(235.0, 0.197), (269.0, 0.224), (313.0, 0.261), (375.0, 0.311)].into_iter().enumerate() {
        let v = view(&res, &format!("Combo {}", k + 1), "M1");
        let (m, d) = (-v.moment(Axis::Z, 14.0) * 12.0, -v.deflection(Axis::Y, 14.0) * 12.0);
        assert!((m / m_want - 1.0).abs() <= 0.03, "combo {}: moment {m} vs {m_want}", k + 1);
        assert!((d / d_want - 1.0).abs() <= 0.05, "combo {}: deflection {d} vs {d_want}", k + 1);
    }
}

/// test_AISC_benchmark_case2 and its weak-axis variant: a cantilever column, two interior nodes, 1 kip
/// side load and axial loads 0, 100, 150, 200 kip; AISC's base moment and tip deflection.
fn aisc_case2(weak: bool) {
    let mut c = model();
    node(&mut c, "N1", 0.0, 0.0, 0.0);
    node(&mut c, "N2", 0.0, 28.0, 0.0);
    node(&mut c, "N4", 0.0, 28.0 / 3.0, 0.0);
    node(&mut c, "N5", 0.0, 28.0 * 2.0 / 3.0, 0.0);
    sup(&mut c, "N1", "111111");
    for n in ["N2", "N4", "N5"] {
        sup(&mut c, n, if weak { "100011" } else { "001110" });
    }
    steel(&mut c);
    let (iy, iz) = (51.4 / 12f64.powi(4), 484.0 / 12f64.powi(4));
    let (iy, iz) = if weak { (iz, iy) } else { (iy, iz) };
    sec(&mut c, "ColumnSection", 14.1 / 144.0, iy, iz, 1.45 / 12f64.powi(4));
    mem(&mut c, "M1", "N1", "N2", "Steel", "ColumnSection");
    for (k, axial) in [0.0, 100.0, 150.0, 200.0].into_iter().enumerate() {
        let case = format!("P{}", k + 1);
        c.node_loads.push(NodeLoad { node: "N2".into(), dof: if weak { DZ } else { DX }, p: 1.0, case: case.clone() });
        if axial != 0.0 {
            c.node_loads.push(NodeLoad { node: "N2".into(), dof: DY, p: -axial, case: case.clone() });
        }
        combo(&mut c, &format!("Combo {}", k + 1), &[(case.as_str(), 1.0)], &[]);
    }
    let res = analyze(&c, &P_DELTA).unwrap();
    // PyNite's expected values: strong axis Mz and dy; weak axis My and dz, with both signs flipped.
    let s = if weak { -1.0 } else { 1.0 };
    for (k, (m_want, d_want)) in [(336.0, -0.901), (469.0, -1.33), (598.0, -1.75), (848.0, -2.56)].into_iter().enumerate() {
        let v = view(&res, &format!("Combo {}", k + 1), "M1");
        let (m, d) = if weak {
            (v.moment(Axis::Y, 0.0) * 12.0, v.deflection(Axis::Z, 28.0) * 12.0)
        } else {
            (v.moment(Axis::Z, 0.0) * 12.0, v.deflection(Axis::Y, 28.0) * 12.0)
        };
        let (m_want, d_want) = (s * m_want, s * d_want);
        assert!((m / m_want - 1.0).abs() <= 0.03, "combo {}: moment {m} vs {m_want}", k + 1);
        assert!((d / d_want - 1.0).abs() <= 0.05, "combo {}: deflection {d} vs {d_want}", k + 1);
    }
}

#[test]
fn aisc_benchmark_case2() {
    aisc_case2(false);
}

#[test]
fn aisc_benchmark_case2_weak_axis() {
    aisc_case2(true);
}

// ---- test_modal_analysis.py ----

fn modal(combo: &str, dir: GlobalDir, gravity: f64, n: usize) -> ModalSettings {
    ModalSettings { modes: n, mass_combo: combo.into(), mass_direction: dir, gravity, hold_loose_rotations: false }
}

/// Euler-Bernoulli cantilever: f_n = beta_n^2 / (2 pi L^2) sqrt(EI / (rho / g A)).
fn analytic_cantilever_frequency(mode: usize, l: f64, e: f64, i: f64, rho: f64, a: f64, g: f64) -> f64 {
    let beta = [1.875104, 4.694091, 7.854757, 10.995541, 14.137168][mode - 1];
    beta * beta / (2.0 * std::f64::consts::PI * l * l) * (e * i / (rho / g * a)).sqrt()
}

/// test_cantilever_frequency: a 20 m cantilever in ten pieces, held to the XY plane, with consistent
/// (self-weight) and lumped (node loads) mass; the first three frequencies within 5% of theory.
#[test]
fn cantilever_frequency() {
    let mut m = model();
    let l = 20.0;
    for i in 0..11 {
        node(&mut m, &format!("N{}", i + 1), l * i as f64 / 10.0, 0.0, 0.0);
        sup(&mut m, &format!("N{}", i + 1), "101110");
    }
    sup(&mut m, "N1", "111111");
    let (e, rho, a, i) = (200e9, 7800.0, 0.01, 8.33e-6);
    mat(&mut m, "Steel", e, 80e9, 0.3, rho);
    sec(&mut m, "BeamSection", a, i, i, 1.67e-6);
    mem(&mut m, "M1", "N1", "N11", "Steel", "BeamSection");
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: -1.0, case: "D1".into() });
    for k in 1..=11 {
        let w = if k == 1 || k == 11 { a * rho * l / 20.0 } else { a * rho * l / 10.0 };
        m.node_loads.push(NodeLoad { node: format!("N{k}"), dof: DY, p: -w, case: "D2".into() });
    }
    combo(&mut m, "Consistent Mass Combo", &[("D1", 1.0)], &[]);
    combo(&mut m, "Lumped Mass Combo", &[("D2", 1.0)], &[]);
    for name in ["Consistent Mass Combo", "Lumped Mass Combo"] {
        let r = modes(&m, &modal(name, GlobalDir::FY, 9.81, 3)).unwrap();
        for (k, f) in r.frequencies.iter().enumerate() {
            let want = analytic_cantilever_frequency(k + 1, l, e, i, rho, a, 9.81);
            assert!((f - want).abs() / want < 0.05, "{name} mode {}: {f} vs {want}", k + 1);
        }
    }
}

/// test_simple_frame_modes: a portal frame, self-weight in the default combination; four positive
/// frequencies.
#[test]
fn simple_frame_modes() {
    let mut m = model();
    for (n, x, y) in [("N1", 0.0, 0.0), ("N2", 5.0, 0.0), ("N3", 0.0, 3.0), ("N4", 5.0, 3.0)] {
        node(&mut m, n, x, y, 0.0);
    }
    sup(&mut m, "N1", "111111");
    sup(&mut m, "N2", "111111");
    mat(&mut m, "Steel", 200e9, 80e9, 0.3, 7800.0);
    sec(&mut m, "Column", 0.1, 8.33e-5, 8.33e-5, 1.67e-5);
    sec(&mut m, "Beam", 0.08, 4.17e-5, 4.17e-5, 8.33e-6);
    mem(&mut m, "Col1", "N1", "N3", "Steel", "Column");
    mem(&mut m, "Col2", "N2", "N4", "Steel", "Column");
    mem(&mut m, "Beam1", "N3", "N4", "Steel", "Beam");
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: 1.0, case: DEFAULT_CASE.into() });
    let r = modes(&m, &modal("Combo 1", GlobalDir::FY, 1.0, 4)).unwrap();
    assert_eq!(r.frequencies.len(), 4);
    assert!(r.frequencies.iter().all(|f| *f > 0.0));
}

fn one_beam() -> Model {
    let mut m = model();
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 5.0, 0.0, 0.0);
    sup(&mut m, "N1", "111111");
    mat(&mut m, "Steel", 200e9, 80e9, 0.3, 7800.0);
    sec(&mut m, "Beam", 0.1, 8.33e-5, 8.33e-5, 1.67e-5);
    mem(&mut m, "M1", "N1", "N2", "Steel", "Beam");
    m
}

/// test_mass_increase: adding a tip mass lowers the first frequency.
#[test]
fn mass_increase() {
    let mut m = one_beam();
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: 1.0, case: "Mass 1".into() });
    m.node_loads.push(NodeLoad { node: "N2".into(), dof: DY, p: -1000.0, case: "Mass 2".into() });
    combo(&mut m, "MassCombo1", &[("Mass 1", 1.0)], &[]);
    combo(&mut m, "MassCombo2", &[("Mass 1", 1.0), ("Mass 2", 1.0)], &[]);
    let f1 = modes(&m, &modal("MassCombo1", GlobalDir::FY, 1.0, 1)).unwrap().frequencies[0];
    let f2 = modes(&m, &modal("MassCombo2", GlobalDir::FY, 1.0, 1)).unwrap().frequencies[0];
    assert!(f2 < f1, "{f2} !< {f1}");
}

/// test_lumped_vs_consistent_mass: ten members N0..N10, fixed at N1 (as PyNite's test has it), mass
/// from distributed loads (lumped) and from self-weight (consistent): fundamentals within 20%.
#[test]
fn lumped_vs_consistent_mass() {
    let mut m = model();
    for k in 0..11 {
        node(&mut m, &format!("N{k}"), k as f64 * 10.0 / 10.0, 0.0, 0.0);
    }
    sup(&mut m, "N1", "111111");
    let (a, rho) = (0.1, 7800.0);
    mat(&mut m, "Steel", 200e9, 80e9, 0.3, rho);
    sec(&mut m, "Beam", a, 8.33e-5, 8.33e-5, 1.67e-5);
    for k in 0..10 {
        let name = format!("M{}", k + 1);
        mem(&mut m, &name, &format!("N{k}"), &format!("N{}", k + 1), "Steel", "Beam");
        dist(&mut m, &name, LoadDir::FY, -rho * a, -rho * a, None, "Lumped");
    }
    combo(&mut m, "Lumped Mass Combo", &[("Lumped", 1.0)], &[]);
    let lumped = modes(&m, &modal("Lumped Mass Combo", GlobalDir::FY, 1.0, 2)).unwrap().frequencies[0];
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: 1.0, case: "Consistent".into() });
    combo(&mut m, "Consistent Mass Combo", &[("Consistent", 1.0)], &[]);
    let consistent = modes(&m, &modal("Consistent Mass Combo", GlobalDir::FY, 1.0, 2)).unwrap().frequencies[0];
    assert!(lumped > 0.0 && consistent > 0.0);
    let ratio = lumped / consistent;
    assert!(0.8 < ratio && ratio < 1.2, "{ratio}");
}

/// test_different_mode_counts: 1, 3 and 5 modes are each returned.
#[test]
fn different_mode_counts() {
    let mut m = one_beam();
    m.self_weight.push(SelfWeight { dir: GlobalDir::FY, factor: 1.0, case: DEFAULT_CASE.into() });
    for n in [1, 3, 5] {
        assert_eq!(modes(&m, &modal("Combo 1", GlobalDir::FY, 1.0, n)).unwrap().frequencies.len(), n);
    }
}

// ---- test_pushover.py (PyNite 3.2.1). PyNite's own answers leave the yield surface (its final
// states reach Phi = 1.017 and 1.186), so these check the plastic collapse instead: the hand value
// where it exists, and a final state on or inside the surface at every piece end. ----

/// `SteelSection` with its material: fy on the material, the plastic moduli on the section.
fn plastic_sec(m: &mut Model, name: &str, props: [f64; 6]) {
    let [a, iy, iz, j, zy, zz] = props;
    m.sections.insert(name.into(), Section { a, iy, iz, j, zy: Some(zy), zz: Some(zz) });
}

fn push_case(m: &mut Model, n: &str, dof: usize, p: f64) {
    m.node_loads.push(NodeLoad { node: n.into(), dof, p, case: "Push".into() });
}

fn push(m: &Model, steps: usize) -> (Results, PushCurve) {
    let s = PushoverSettings {
        push_combo: "Pushover".into(),
        steps,
        max_retries: 30,
        p_delta: false,
        control: None,
        combo_tags: None,
        hold_loose_rotations: false,
    };
    let r = pushover(m, &s).unwrap();
    let c = r.curves.get("Primary").cloned().unwrap_or_else(|| panic!("{:?}", r.results.combos));
    (r.results, c)
}

/// The largest Orbison Phi over every member's stations (`STEPS` + 1 along each).
fn largest_phi(m: &Model, r: &Results) -> f64 {
    let mut worst: f64 = 0.0;
    for (name, mm) in &m.members {
        let (s, fy) = (&m.sections[&mm.section], m.materials[&mm.material].fy.unwrap());
        let v = r.member("Primary", name).unwrap();
        for k in 0..=40 {
            let x = v.length() * k as f64 / 40.0;
            let (p, a, b) = (v.axial(x) / (fy * s.a), v.moment(Axis::Y, x) / (fy * s.zy.unwrap()), v.moment(Axis::Z, x) / (fy * s.zz.unwrap()));
            let phi = p * p + b * b + a.powi(4) + 3.5 * p * p * b * b + 3.0 * p.powi(6) * a * a + 4.5 * b.powi(4) * a * a;
            worst = worst.max(phi);
        }
    }
    worst
}

/// test_plastic_beam (Matrix Structural Analysis, 2nd edition, Examples 8.6 and 10.4): a propped
/// beam-column, axial P and 0.3P across at a third of the span. With the axial force P throughout,
/// statics gives the collapse 0.3P · 96 = 2.5 Mpc(P) (hinges at the fixed end and under the load),
/// with Mpc on Orbison's surface: P = 330.766, 0.98739 of the 334.99 pushed. The port's step-wise
/// hinges drift a little outside the surface (no return to it), so 1e-4. PyNite pushes on to 1.0.
#[test]
fn plastic_beam() {
    let mut m = model();
    m.materials.insert("Stl_A992".into(), Material { e: 29000.0, g: 11200.0, nu: 0.3, weight_density: 0.490 / 1728.0, fy: Some(50.0) });
    plastic_sec(&mut m, "W12x65", [19.1, 20.0, 533.0, 1.0, 15.0, 96.8]);
    node(&mut m, "N1", 0.0, 0.0, 0.0);
    node(&mut m, "N2", 96.0, 0.0, 0.0);
    node(&mut m, "N3", 288.0, 0.0, 0.0);
    sup(&mut m, "N1", "111111");
    sup(&mut m, "N3", "011000");
    mem(&mut m, "M1", "N1", "N3", "Stl_A992", "W12x65");
    let p = 334.99;
    push_case(&mut m, "N2", DY, -0.3 * p);
    push_case(&mut m, "N3", DX, -p);
    combo(&mut m, "Primary", &[], &[]);
    combo(&mut m, "Pushover", &[("Push", 1.0)], &[]);
    let (r, c) = push(&m, 100);
    assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
    assert!((c.load_factor - 0.987392).abs() < 1e-4, "{}", c.load_factor);
    let xs: Vec<f64> = c.hinges.iter().map(|h| h.x).collect();
    assert_eq!(xs, vec![0.0, 96.0]);
    // M_ba = M_bc (PyNite's trace check): the moment is continuous across N2.
    let v = r.member("Primary", "M1").unwrap();
    let (before, after) = (v.moment(Axis::Z, 96.0 - 1e-9), v.moment(Axis::Z, 96.0));
    assert!((before - after).abs() <= 1e-6 * after.abs(), "{before} {after}");
    assert!(largest_phi(&m, &r) < 1.0 + 2e-3, "{}", largest_phi(&m, &r));
}

/// test_moment_frame_pushover_example (Example 10.5): a pinned-base portal in kip and ft. The first
/// hinge is at the top of the heavily compressed right column (PyNite agrees step for step until
/// then: `oracle/pushover-moment-frame-elastic`), then the beam under the 60-kip load: the
/// combined mechanism. The beam hinge carries the beam's Mp, 731.9 kip-ft in PyNite's test (2%).
#[test]
fn moment_frame_pushover_example() {
    let mut m = model();
    for (n, x, y) in [("a", 0.0, 0.0), ("b", 0.0, 24.0), ("c", 20.0, 24.0), ("d", 60.0, 24.0), ("e", 60.0, 0.0)] {
        node(&mut m, n, x, y, 0.0);
    }
    for (n, x, y) in [("f", 0.0, 12.0), ("g", 60.0, 12.0), ("h", 10.0, 24.0), ("i", 40.0, 24.0)] {
        node(&mut m, n, x, y, 0.0);
    }
    m.materials.insert("Steel".into(), Material { e: 29000.0 * 144.0, g: 11200.0 * 144.0, nu: 0.3, weight_density: 0.49, fy: Some(36.0 * 144.0) });
    let (f2, f3, f4) = (144.0, 1728.0, 20736.0);
    plastic_sec(&mut m, "W10x45", [13.3 / f2, 53.4 / f4, 248.0 / f4, 1.51 / f4, 20.3 / f3, 54.9 / f3]);
    plastic_sec(&mut m, "W27x84", [24.8 / f2, 106.0 / f4, 2850.0 / f4, 2.81 / f4, 33.2 / f3, 244.0 / f3]);
    mem(&mut m, "ab", "a", "b", "Steel", "W10x45");
    mem(&mut m, "bc", "b", "c", "Steel", "W27x84");
    mem(&mut m, "cd", "c", "d", "Steel", "W27x84");
    mem(&mut m, "ed", "e", "d", "Steel", "W10x45");
    sup(&mut m, "a", "111110");
    sup(&mut m, "e", "111110");
    sup(&mut m, "b", "001000");
    sup(&mut m, "d", "001000");
    push_case(&mut m, "b", DX, 0.99 * 6.0);
    push_case(&mut m, "c", DY, 0.99 * -60.0);
    push_case(&mut m, "d", DY, 0.99 * -120.0);
    combo(&mut m, "Primary", &[], &[]);
    combo(&mut m, "Pushover", &[("Push", 1.0)], &[]);
    let (r, c) = push(&m, 100);
    assert_eq!(c.status, PushStatus::Mechanism, "{c:?}");
    let first = &c.hinges[0];
    assert_eq!((first.member.as_str(), first.x, first.step), ("ed", 24.0, 86), "{:?}", c.hinges);
    assert!(c.hinges.iter().any(|h| h.member == "bc" && h.x == 20.0), "{:?}", c.hinges);
    let mc = r.member("Primary", "bc").unwrap().moment(Axis::Z, 20.0).abs();
    assert!((mc - 731.9).abs() <= 0.02 * 731.9, "{mc}");
    assert!(largest_phi(&m, &r) < 1.0 + 2e-3, "{}", largest_phi(&m, &r));
    let Some(ComboOutcome::Solved(state)) = r.combos.get("Primary") else { panic!() };
    assert!(state.statics.relative < 1e-9, "{:?}", state.statics);
}
