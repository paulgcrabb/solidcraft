//! Hostile input: whatever a design file or control channel sends, `analyze` and the result queries
//! return `Ok` or `Err`; they never panic, hang or run past the caps. Test code of the crate
//! (adapted from nothing in PyNite, which raises on bad input).

use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};

use solidcraft_structure::*;

/// xorshift64*, seeded; no `rand` dependency.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    /// Uniform in [lo, hi).
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * ((self.next() >> 11) as f64 / (1u64 << 53) as f64)
    }
}

const HOSTILE: [f64; 7] = [0.0, -1.0, 1e-300, 1e300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

/// A number in [lo, hi), or with probability `p` one of {0, -1, 1e-300, 1e300, NaN, inf, -inf}.
fn num(r: &mut Rng, p: f64, lo: f64, hi: f64) -> f64 {
    if r.chance(p) { HOSTILE[r.below(HOSTILE.len())] } else { r.range(lo, hi) }
}

const DIRS: [LoadDir; 12] = [
    LoadDir::Fx,
    LoadDir::Fy,
    LoadDir::Fz,
    LoadDir::Mx,
    LoadDir::My,
    LoadDir::Mz,
    LoadDir::FX,
    LoadDir::FY,
    LoadDir::FZ,
    LoadDir::MX,
    LoadDir::MY,
    LoadDir::MZ,
];

fn random_model(r: &mut Rng) -> (Model, Settings) {
    // Hostility of this model: from clean to every number suspect.
    let p: f64 = [0.0, 0.0, 0.0, 0.01, 0.05, 0.3, 1.0][r.below(7)];
    let n = 1 + r.below(50);
    let mut m = Model::default();
    let node_name = |r: &mut Rng| if r.chance(p.min(0.5) * 0.3) { "ghost".to_string() } else { format!("n{}", r.below(n)) };
    let dof = |r: &mut Rng| if r.chance(p) { r.below(8) } else { r.below(6) };
    for k in 0..n {
        m.nodes.insert(format!("n{k}"), Node { x: num(r, p, -3000.0, 3000.0), y: num(r, p, -3000.0, 3000.0), z: num(r, p, -3000.0, 3000.0) });
    }
    for k in 0..1 + r.below(2) {
        m.materials.insert(
            format!("M{k}"),
            Material {
                e: num(r, p, 1e5, 3e5),
                g: num(r, p, 4e4, 1.2e5),
                nu: num(r, p, 0.1, 0.4),
                weight_density: num(r, p, 0.0, 1e-4),
                fy: r.chance(0.5).then(|| num(r, p, 200.0, 400.0)),
            },
        );
        m.sections.insert(
            format!("S{k}"),
            Section { a: num(r, p, 10.0, 1000.0), iy: num(r, p, 1e3, 1e6), iz: num(r, p, 1e3, 1e6), j: num(r, p, 1e3, 1e6), zy: None, zz: None },
        );
    }
    let mat_name = |r: &mut Rng| if r.chance(p * 0.1) { "nope".to_string() } else { format!("M{}", r.below(m.materials.len())) };
    let sec_name = |r: &mut Rng, ns: usize| if r.chance(p * 0.1) { "nope".to_string() } else { format!("S{}", r.below(ns)) };
    let ns = m.sections.len();
    // Half the models: a chain of members from a fully fixed first node, so the solver really runs.
    let chain = r.chance(0.5);
    let mut members = Vec::new();
    if chain {
        for k in 1..n {
            members.push((format!("n{}", k - 1), format!("n{k}")));
        }
        m.supports.insert("n0".into(), [true; 6]);
    }
    for _ in 0..r.below(60) {
        let (a, mut b) = (node_name(r), node_name(r));
        if a == b && !r.chance(p) {
            b = format!("n{}", (a.trim_start_matches('n').parse::<usize>().unwrap_or(0) + 1) % n);
        }
        members.push((a, b));
    }
    for (k, (i, j)) in members.into_iter().enumerate() {
        let mut releases = [false; 12];
        for x in releases.iter_mut() {
            *x = r.chance(0.05);
        }
        releases[9] &= r.chance(p);
        let kind = [Behaviour::Both, Behaviour::Both, Behaviour::TensionOnly, Behaviour::CompressionOnly][r.below(4)];
        let off = |r: &mut Rng| if r.chance(0.2) { [num(r, p, -50.0, 50.0), num(r, p, -50.0, 50.0), num(r, p, -50.0, 50.0)] } else { [0.0; 3] };
        let (offset_i, offset_j) = (off(r), off(r));
        m.members.insert(
            format!("m{k}"),
            Member {
                i,
                j,
                material: mat_name(r),
                section: sec_name(r, ns),
                rotation_deg: if r.chance(0.3) { num(r, p, -180.0, 180.0) } else { 0.0 },
                local_y: r.chance(0.2).then(|| [num(r, p, -1.0, 1.0), num(r, p, -1.0, 1.0), num(r, p, -1.0, 1.0)]),
                releases,
                kind,
                offset_i,
                offset_j,
            },
        );
    }
    for k in 0..r.below(10) {
        m.springs.insert(
            format!("s{k}"),
            Spring {
                i: format!("n{}", k % n),
                j: format!("n{}", (k + 1) % n),
                k: num(r, p, 1.0, 1e6),
                kind: [Behaviour::Both, Behaviour::TensionOnly, Behaviour::CompressionOnly][r.below(3)],
            },
        );
    }
    for _ in 0..r.below(n + 3) {
        let mut s = [false; 6];
        for x in s.iter_mut() {
            *x = r.chance(0.7);
        }
        m.supports.insert(node_name(r), s);
    }
    for _ in 0..r.below(5) {
        m.support_springs.push(SupportSpring {
            node: node_name(r),
            dof: dof(r),
            k: num(r, p, 1.0, 1e6),
            direction: [SpringDirection::Both, SpringDirection::Plus, SpringDirection::Minus][r.below(3)],
        });
    }
    for _ in 0..r.below(5) {
        m.enforced.push(Enforced { node: node_name(r), dof: dof(r), value: num(r, p, -10.0, 10.0) });
    }
    let case = |r: &mut Rng| ["Case 1", "Case 1", "D", "L"][r.below(4)].to_string();
    let member_name = |r: &mut Rng| if r.chance(p * 0.1) { "mx".to_string() } else { format!("m{}", r.below(m.members.len().max(1))) };
    for _ in 0..r.below(10) {
        m.node_loads.push(NodeLoad { node: node_name(r), dof: dof(r), p: num(r, p, -1e4, 1e4), case: case(r) });
    }
    for _ in 0..r.below(10) {
        m.member_point_loads.push(MemberPointLoad {
            member: member_name(r),
            dir: DIRS[r.below(12)],
            p: num(r, p, -1e4, 1e4),
            x: num(r, p, 0.0, 50.0),
            case: case(r),
        });
    }
    for _ in 0..r.below(10) {
        m.member_dist_loads.push(MemberDistLoad {
            member: member_name(r),
            dir: if r.chance(p) { DIRS[r.below(12)] } else { DIRS[[0, 1, 2, 6, 7, 8][r.below(6)]] },
            w1: num(r, p, -100.0, 100.0),
            w2: num(r, p, -100.0, 100.0),
            x1: r.chance(0.5).then(|| num(r, p, 0.0, 20.0)),
            x2: r.chance(0.5).then(|| num(r, p, 20.0, 50.0)),
            case: case(r),
        });
    }
    for _ in 0..r.below(3) {
        m.self_weight.push(SelfWeight {
            dir: [GlobalDir::FX, GlobalDir::FY, GlobalDir::FZ][r.below(3)],
            factor: num(r, p, -1.5, 1.5),
            case: case(r),
        });
    }
    for k in 0..r.below(4) {
        let mut factors = BTreeMap::new();
        for _ in 0..1 + r.below(3) {
            factors.insert(case(r), num(r, p, -2.0, 2.0));
        }
        let tags = if r.chance(0.5) { vec!["t".to_string()] } else { vec![] };
        m.combos.insert(format!("C{k}"), Combo { factors, tags });
    }
    let s = Settings {
        combo_tags: r.chance(0.3).then(|| vec!["t".to_string()]),
        statics_is_error: r.chance(0.3),
        hold_loose_rotations: r.chance(0.5),
        max_iter: [0, 1, 30, 31, u32::MAX][r.below(5)],
        spring_tolerance: num(r, p.max(0.1), 0.0, 1e-3),
        member_tolerance: num(r, p.max(0.1), 0.0, 1e-3),
        p_delta: r.chance(0.5),
    };
    (m, s)
}

/// Every query a caller can make of a solved combination, with hostile positions and counts.
fn query_everything(r: &Results, m: &Model, rng: &mut Rng) {
    let combos: Vec<String> = r.combos.keys().cloned().chain(["Combo 1".to_string(), "bogus".to_string()]).collect();
    let mut members: Vec<String> = m.members.keys().take(3).cloned().collect();
    members.push("ghost".into());
    for c in &combos {
        for name in &members {
            let Ok(v) = r.member(c, name) else { continue };
            let mut xs: Vec<f64> = HOSTILE.to_vec();
            xs.extend([v.length(), v.length() * 0.5, -v.length(), 2.0 * v.length() + 1.0]);
            xs.push(rng.range(0.0, v.length().max(1.0)));
            for &x in &xs {
                for a in [Axis::X, Axis::Y, Axis::Z] {
                    let _ = (v.shear(a, x), v.moment(a, x), v.deflection(a, x), v.rel_deflection(a, x));
                }
                let _ = (v.axial(x), v.torque(x));
            }
            for a in [Axis::X, Axis::Y, Axis::Z] {
                let _ = (v.max_shear(a), v.min_shear(a), v.max_moment(a), v.min_moment(a), v.max_deflection(a), v.min_deflection(a));
                for n in [0, 1, 2, 3, 11, usize::MAX] {
                    let _ = (v.shear_array(a, n), v.moment_array(a, n), v.deflection_array(a, n), v.rel_deflection_array(a, n));
                }
            }
            for n in [0, 1, 5, usize::MAX] {
                let _ = (v.axial_array(n), v.torque_array(n));
            }
            let _ = (v.max_axial(), v.min_axial(), v.max_torque(), v.min_torque());
        }
    }
}

/// 2 000 seeded random models, from clean to every number hostile and every reference possibly
/// dangling: `analyze` returns `Ok` or `Err`, and so does every result query. No panic.
#[test]
fn random_models_never_panic() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let (mut solved, mut stuck, mut refused) = (0, 0, 0);
    let mut panics = Vec::new();
    for k in 0..2000 {
        let (m, s) = random_model(&mut rng);
        let mut q = Rng(rng.next() | 1);
        let out = catch_unwind(AssertUnwindSafe(|| {
            let r = analyze(&m, &s);
            if let Ok(r) = &r {
                query_everything(r, &m, &mut q);
            }
            r.map(|r| {
                let any = |f: fn(&ComboOutcome) -> bool| r.combos.values().any(f);
                (any(|o| matches!(o, ComboOutcome::Solved(_))), any(|o| matches!(o, ComboOutcome::Failed(StructError::NotConverged { .. }))))
            })
        }));
        match out {
            Ok(Ok((true, _))) => solved += 1,
            // The tension/compression iteration ran and gave up: it reached the solver too.
            Ok(Ok((false, true))) => stuck += 1,
            Ok(_) => refused += 1,
            Err(_) => panics.push(k),
        }
    }
    assert!(panics.is_empty(), "models that panicked (index in the seeded sequence): {panics:?}");
    // The generator must reach the solver, not only the validator.
    assert!(solved + stuck >= 100, "only {solved} (+ {stuck} not converged) of 2000 models were solved ({refused} refused)");
}

/// Modal analysis of the same random models, with hostile settings: never a panic, and some solve.
#[test]
fn random_modal_models_never_panic() {
    let mut rng = Rng(0x51_7CC1_B727_220A);
    let (mut solved, mut panics) = (0, Vec::new());
    for k in 0..1000 {
        let (m, _) = random_model(&mut rng);
        let mut combos: Vec<String> = m.combos.keys().cloned().collect();
        combos.extend(["Combo 1".to_string(), "bogus".to_string()]);
        let s = ModalSettings {
            // Half the draws valid, so the solver is reached and not only the validation.
            modes: if rng.chance(0.5) { [1, 3, 12][rng.below(3)] } else { [0, MAX_MODES, MAX_MODES + 1, usize::MAX][rng.below(4)] },
            mass_combo: combos[rng.below(combos.len())].clone(),
            mass_direction: [GlobalDir::FX, GlobalDir::FY, GlobalDir::FZ][rng.below(3)],
            gravity: if rng.chance(0.5) { 9806.65 } else { [1.0, 0.0, -1.0, f64::NAN, f64::INFINITY, 1e-300, 1e300][rng.below(7)] },
            hold_loose_rotations: rng.chance(0.5),
        };
        match catch_unwind(AssertUnwindSafe(|| modes(&m, &s))) {
            Ok(Ok(r)) => {
                assert!(r.frequencies.iter().all(|f| f.is_finite() && *f >= 0.0), "{r:?}");
                solved += 1;
            }
            Ok(Err(_)) => {}
            Err(_) => panics.push(k),
        }
    }
    assert!(panics.is_empty(), "models that panicked (index in the seeded sequence): {panics:?}");
    assert!(solved >= 20, "only {solved} of 1000 modal models solved");
}

/// 3 000 seeded random models pushed over (most random models are refused or unstable): half get yield strengths and plastic moduli (sometimes
/// hostile) and no one-way elements, so the push is reached and not only the refusals. `pushover`
/// and every query of its results return `Ok` or `Err`; no panic, and every load factor is in 0..=1.
#[test]
fn random_pushover_models_never_panic() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let (mut pushed, mut panics) = (0, Vec::new());
    for k in 0..3000 {
        let (mut m, settings) = random_model(&mut rng);
        let valid = rng.chance(0.5);
        if valid {
            for mat in m.materials.values_mut() {
                mat.fy = Some(if rng.chance(0.9) { num(&mut rng, 0.0, 100.0, 500.0) } else { HOSTILE[rng.below(HOSTILE.len())] });
            }
            for sec in m.sections.values_mut() {
                sec.zy = Some(num(&mut rng, 0.05, 1e2, 1e5));
                sec.zz = Some(num(&mut rng, 0.05, 1e2, 1e5));
            }
            m.members.values_mut().for_each(|x| x.kind = Behaviour::Both);
            m.springs.values_mut().for_each(|x| x.kind = Behaviour::Both);
            m.support_springs.iter_mut().for_each(|x| x.direction = SpringDirection::Both);
            m.combos.insert("Primary".into(), Combo { factors: BTreeMap::new(), tags: vec![] });
        }
        let mut combos: Vec<String> =
            m.combos.iter().filter(|(n, c)| !valid || (*n != "Primary" && !c.factors.is_empty())).map(|(n, _)| n.clone()).collect();
        if !valid || combos.is_empty() {
            combos.push("bogus".into());
        }
        let nodes: Vec<String> = m.nodes.keys().cloned().chain((!valid).then(|| "nowhere".to_string())).collect();
        let s = PushoverSettings {
            push_combo: combos[rng.below(combos.len())].clone(),
            steps: if valid || rng.chance(0.8) { [1, 5, 20][rng.below(3)] } else { [0, MAX_STEPS + 1][rng.below(2)] },
            max_retries: if valid || rng.chance(0.9) { 30 } else { [0, 1, MAX_RETRIES + 1][rng.below(3)] },
            p_delta: rng.chance(0.3),
            control: rng.chance(0.3).then(|| Control {
                node: nodes[rng.below(nodes.len())].clone(),
                dof: rng.below(if valid { 6 } else { 7 }),
                limit: if valid || rng.chance(0.8) { num(&mut rng, 0.0, 1e-3, 10.0) } else { HOSTILE[rng.below(HOSTILE.len())] },
            }),
            combo_tags: settings.combo_tags.clone(),
            hold_loose_rotations: rng.chance(0.5),
        };
        match catch_unwind(AssertUnwindSafe(|| {
            let r = pushover(&m, &s)?;
            query_everything(&r.results, &m, &mut Rng(k as u64 + 1));
            Ok::<_, StructError>(r)
        })) {
            Ok(Ok(r)) => {
                for c in r.curves.values() {
                    assert!((0.0..=1.0 + 1e-12).contains(&c.load_factor), "{c:?}");
                    assert!(c.points.iter().all(|p| p.load_factor.is_finite() && p.control.is_none_or(f64::is_finite)), "{c:?}");
                    pushed += 1;
                }
            }
            Ok(Err(_)) => {}
            Err(_) => panics.push(k),
        }
    }
    assert!(panics.is_empty(), "models that panicked (index in the seeded sequence): {panics:?}");
    assert!(pushed >= 30, "only {pushed} pushes of 3000 models finished");
}

/// One combination past the cap is refused as too large, before anything is solved.
#[test]
fn caps_hold() {
    let mut m = Model::default();
    m.nodes.insert("a".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
    for k in 0..=MAX_COMBOS {
        m.combos.insert(format!("C{k}"), Combo { factors: BTreeMap::from([(DEFAULT_CASE.to_string(), 1.0)]), tags: vec![] });
    }
    assert_eq!(m.combos.len(), MAX_COMBOS + 1);
    assert_eq!(analyze(&m, &Settings::default()).err(), Some(StructError::TooLarge { what: "load combinations".into(), limit: MAX_COMBOS as u64 }));
    // At the cap it is accepted by the validator.
    m.combos.remove("C0");
    assert_eq!(m.validate(), Ok(()));
}

/// 1 000 seeded random quad models: a 3 × 3 node grid (corners jittered, sometimes hostile
/// numbers), quads over its cells or over random nodes (bow-ties, repeats, dangling names),
/// pressures, supports. `analyze` and every quad query return `Ok` or `Err`; no panic.
#[test]
fn random_quad_models_never_panic() {
    let mut r = Rng(0x2545_F491_4F6C_DD1D);
    let (mut solved, mut panics) = (0, Vec::new());
    for k in 0..1000 {
        let p: f64 = [0.0, 0.0, 0.01, 0.05, 0.3][r.below(5)];
        let mut m = Model::default();
        for (n, (i, j)) in (0..3).flat_map(|j| (0..3).map(move |i| (i, j))).enumerate() {
            let jit = |r: &mut Rng| num(r, p, -100.0, 100.0);
            let (x, y, z) = (500.0 * i as f64 + jit(&mut r), 500.0 * j as f64 + jit(&mut r), jit(&mut r));
            m.nodes.insert(format!("n{n}"), Node { x, y, z });
        }
        m.materials
            .insert("M".into(), Material { e: num(&mut r, p, 1e5, 3e5), g: 8e4, nu: num(&mut r, p, 0.0, 0.45), weight_density: 0.0, fy: None });
        let name = |r: &mut Rng| if r.chance(p * 0.3) { "ghost".to_string() } else { format!("n{}", r.below(9)) };
        for (q, c) in [0, 1, 3, 4].into_iter().enumerate() {
            let mut ns = [c, c + 1, c + 4, c + 3].map(|n| format!("n{n}"));
            if r.chance(0.05) {
                ns = std::array::from_fn(|_| name(&mut r));
            }
            let [i, j, mm, n] = ns;
            let kx = num(&mut r, p, 0.5, 1.0);
            let ky = if r.chance(0.1) { num(&mut r, p, 0.5, 1.0) } else { kx };
            m.quads.insert(format!("q{q}"), Quad { i, j, m: mm, n, t: num(&mut r, p, 1.0, 20.0), material: "M".into(), kx_mod: kx, ky_mod: ky });
        }
        for _ in 0..r.below(6) {
            let element = if r.chance(p * 0.2) { "qx".to_string() } else { format!("q{}", r.below(4)) };
            m.pressures.push(Pressure { element, p: num(&mut r, p, -0.1, 0.1), case: DEFAULT_CASE.into() });
        }
        for _ in 0..r.below(4) {
            m.node_loads.push(NodeLoad { node: name(&mut r), dof: r.below(6), p: num(&mut r, p, -1e3, 1e3), case: DEFAULT_CASE.into() });
        }
        for n in ["n0", "n2", "n6", "n8"] {
            let mut s = [true, true, true, false, false, false];
            for x in s.iter_mut() {
                *x = *x || r.chance(0.1);
            }
            if r.chance(0.9) {
                m.supports.insert(n.into(), s);
            }
        }
        let s = Settings { hold_loose_rotations: r.chance(0.5), statics_is_error: r.chance(0.3), ..Settings::default() };
        let mut q = Rng(r.next() | 1);
        let out = catch_unwind(AssertUnwindSafe(|| {
            let res = analyze(&m, &s);
            if let Ok(res) = &res {
                for c in res.combos.keys().map(String::as_str).chain(["bogus"]) {
                    for name in m.quads.keys().map(String::as_str).chain(["ghost"]) {
                        let Ok(v) = res.quad(c, name) else { continue };
                        for &x in HOSTILE.iter().chain(&[q.range(-2.0, 2.0)]) {
                            let _ = (v.moment(x, -x), v.shear(x, 0.3), v.membrane(-0.3, x));
                        }
                    }
                }
            }
            res.is_ok_and(|res| res.combos.values().any(|o| matches!(o, ComboOutcome::Solved(_))))
        }));
        match out {
            Ok(true) => solved += 1,
            Ok(false) => {}
            Err(_) => panics.push(k),
        }
    }
    assert!(panics.is_empty(), "quad models that panicked (index in the seeded sequence): {panics:?}");
    assert!(solved >= 200, "only {solved} of 1000 quad models were solved");
}
