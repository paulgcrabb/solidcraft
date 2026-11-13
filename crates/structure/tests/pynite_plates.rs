//! PyNite's quad tests, ported to `Model`, plus checks against PyNite 3.2.1 run on the same models.
//! Adapted from PyNite 3.2.1 `Testing/test_plates&quads.py` (MIT, see the notice in `lib.rs`):
//! test_hydrostatic_quad. PyNite builds its grid with `Mesh.RectangleMesh`; [`grid`] builds the same
//! nodes and quads here (the crate has no mesh generator).
//!
//! Reference numbers marked "PyNite" come from PyNite 3.2.1 (numpy 2.5.4) run on the same model.
//! PyNite 3.2.1's own `local=False` quad results raise under numpy 2 (`float()` of a 1-element
//! array); their global values below apply PyNite's formulas (Quad3D.py 1074-1092, 1154-1176,
//! 1216-1238) to its local values.

use solidcraft_structure::*;

const DZ: usize = 2;

fn mat(m: &mut Model, name: &str, e: f64, nu: f64) {
    m.materials.insert(name.into(), Material { e, g: e / (2.0 * (1.0 + nu)), nu, weight_density: 0.0, fy: None });
}

fn node(m: &mut Model, n: &str, x: f64, y: f64, z: f64) {
    m.nodes.insert(n.into(), Node { x, y, z });
}

fn quad(m: &mut Model, name: &str, ns: [&str; 4], t: f64, material: &str) {
    let [i, j, mm, n] = ns.map(String::from);
    m.quads.insert(name.into(), Quad { i, j, m: mm, n, t, material: material.into(), kx_mod: 1.0, ky_mod: 1.0 });
}

fn pressure(m: &mut Model, element: &str, p: f64, case: &str) {
    m.pressures.push(Pressure { element: element.into(), p, case: case.into() });
}

/// `bits` = DX DY DZ RX RY RZ as '1' (held) or '0'.
fn sup(m: &mut Model, n: &str, bits: &str) {
    let mut s = [false; 6];
    for (k, c) in bits.chars().enumerate() {
        s[k] = c == '1';
    }
    m.supports.insert(n.into(), s);
}

fn solved<'a>(r: &'a Results, combo: &str) -> &'a ComboResults {
    match r.combos.get(combo) {
        Some(ComboOutcome::Solved(c)) => c,
        other => panic!("{combo}: {other:?}"),
    }
}

/// Relative, with an absolute floor (`floor` = 1e-9 × the case's largest value).
fn rel(got: f64, want: f64, tol: f64, floor: f64) {
    assert!((got - want).abs() <= (tol * want.abs()).max(floor), "got {got}, want {want}");
}

/// PyNite's `RectangleMesh.generate` in the XY plane at the origin with no control points: nodes
/// `N1..` row by row from y = 0 (x accumulated by the step, as PyNite does), quads `Q1..` with
/// nodes i, j, m, n anticlockwise from the lower left.
fn grid(a: f64, b: f64, size: f64) -> (Vec<(String, [f64; 2])>, Vec<(String, [String; 4])>) {
    let r10 = |x: f64| (x * 1e10).round() / 1e10;
    let steps = |len: f64| {
        let h = len / (len / size).max(1.0).ceil();
        let mut v = Vec::new();
        let mut x = 0.0;
        while r10(x) <= r10(len) {
            v.push(x);
            x += h;
        }
        v
    };
    let (xs, ys) = (steps(a), steps(b));
    let mut nodes = Vec::new();
    for y in &ys {
        for x in &xs {
            nodes.push((format!("N{}", nodes.len() + 1), [*x, *y]));
        }
    }
    let (cols, rows) = (xs.len() - 1, ys.len() - 1);
    let mut quads = Vec::new();
    for r in 0..rows {
        for c in 0..cols {
            let i = r * (cols + 1) + c + 1;
            let (j, mm) = (i + 1, i + cols + 2);
            let n = mm - 1;
            quads.push((format!("Q{}", r * cols + c + 1), [i, j, mm, n].map(|k| format!("N{k}"))));
        }
    }
    (nodes, quads)
}

fn grid_model(a: f64, b: f64, size: f64, t: f64, material: &str, m: &mut Model) -> Vec<(String, [f64; 2])> {
    let (nodes, quads) = grid(a, b, size);
    for (n, [x, y]) in &nodes {
        node(m, n, *x, *y, 0.0);
    }
    for (q, ns) in &quads {
        quad(m, q, [&ns[0], &ns[1], &ns[2], &ns[3]], t, material);
    }
    nodes
}

#[test]
fn grid_numbers_like_pynite() {
    let (nodes, quads) = grid(10.0, 15.0, 1.0);
    assert_eq!((nodes.len(), quads.len()), (176, 150));
    assert_eq!(nodes[1], ("N2".to_string(), [1.0, 0.0]));
    assert_eq!(nodes[11], ("N12".to_string(), [0.0, 1.0]));
    // PyNite: Q1 = N1 N2 N13 N12, Q11 = N12 N13 N24 N23, Q75 = N82 N83 N94 N93.
    assert_eq!(quads[0].1, ["N1", "N2", "N13", "N12"].map(String::from));
    assert_eq!(quads[10].1, ["N12", "N13", "N24", "N23"].map(String::from));
    assert_eq!(quads[74].1, ["N82", "N83", "N94", "N93"].map(String::from));
}

// ---- test_plates&quads.py ----

#[test]
fn test_hydrostatic_quad() {
    let mut m = Model::default();
    let (t, mesh_size, a, b) = (1.0, 1.0, 10.0, 15.0);
    let e = 57000.0 * 4500f64.sqrt() * 144.0;
    let nu = 1.0 / 6.0;
    m.materials.insert("Concrete".into(), Material { e, g: 0.4 * e, nu, weight_density: 150.0, fy: None });
    let nodes = grid_model(a, b, mesh_size, t, "Concrete", &mut m);
    for (n, [x, y]) in &nodes {
        if *x == 0.0 || *x == a || *y == 0.0 {
            sup(&mut m, n, "111111");
        }
    }
    let quads: Vec<(String, Quad)> = m.quads.iter().map(|(k, v)| (k.clone(), v.clone())).collect();
    for (name, q) in &quads {
        let y = |n: &String| m.nodes[n].y;
        let yavg = (y(&q.i) + y(&q.j) + y(&q.m) + y(&q.n)) / 4.0;
        pressure(&mut m, name, 62.4 * (b - yavg), "Hydrostatic");
    }
    m.combos.insert("F".into(), Combo { factors: [("Hydrostatic".to_string(), 1.0)].into(), tags: vec![] });
    let res = analyze(&m, &Settings::default()).unwrap();
    let c = solved(&res, "F");
    let dz = nodes.iter().filter(|(_, [_, y])| *y == b).map(|(n, _)| c.displacements[n][DZ]).fold(f64::MIN, f64::max);

    // PyNite's check: within 15% of Timoshenko's Table 45.
    let q = 62.4 * b;
    let d = e * t.powi(3) / (12.0 * (1.0 - nu * nu));
    let expected = 0.00042 * q * a.powi(4) / d;
    assert!((dz / expected - 1.0).abs() < 0.15, "Failed Timoshenko quadrilateral hydrostatic test: {dz} vs {expected}");

    // PyNite on the same model.
    rel(dz, 7.647741960488038e-05, 1e-6, 0.0);
    let floor = 1e-9 * 1710.670096040664;
    let v = res.quad(&m, "F", "Q75").unwrap();
    for (r, s, mo, sh) in [
        (0.0, 0.0, [1666.7828755634257, 666.1433029857424, 32.750345981929755], [203.71148494619325, -224.84945145244615]),
        (1.0, 1.0, [1710.670096040664, 576.5070414077353, 23.258238579687916], [198.48553285431188, -231.35034492487466]),
        (-1.0, 0.5, [1535.1090014288025, 575.6156523288947, 52.21392296477077], [201.09850890025254, -218.34855798001757]),
    ] {
        for (g, w) in v.moment(r, s, true).iter().zip(mo) {
            rel(*g, w, 1e-6, floor);
        }
        // Global (the XY plane): My changes sign (PyNite's global formula).
        for (g, w) in v.moment(r, s, false).iter().zip([mo[0], -mo[1], mo[2]]) {
            rel(*g, w, 1e-6, floor);
        }
        for (g, w) in v.shear(r, s, true).iter().zip(sh) {
            rel(*g, w, 1e-6, floor);
        }
        for (g, w) in v.shear(r, s, false).iter().zip(sh) {
            rel(*g, w, 1e-6, floor);
        }
    }
    let rxn = c.reactions["N1"];
    let want = [0.0, 0.0, -204.30083953653005, -237.8219627986159, 237.67470432692272, 0.0];
    for (g, w) in rxn.iter().zip(want) {
        rel(*g, w, 1e-6, 1e-9 * 237.8219627986159);
    }
    assert!(c.statics.relative < 1e-9, "{:?}", c.statics);
}

// ---- checks against PyNite run on models built here ----

/// Two quads in an inclined plane (one with kx_mod = ky_mod = 0.7), cantilevered from one edge,
/// with node forces and moments in a case "L" and surface pressures in a case "P".
#[test]
fn skewed_shell_matches_pynite() {
    let mut m = Model::default();
    for (n, p) in [
        ("A", [10.0, 20.0, 30.0]),
        ("B", [910.0, 200.0, 300.0]),
        ("C", [1895.0, 448.0, 622.0]),
        ("D", [-115.0, 811.0, 416.5]),
        ("E", [870.0, 1059.0, 738.5]),
        ("F", [1720.0, 1280.0, 1020.0]),
    ] {
        node(&mut m, n, p[0], p[1], p[2]);
    }
    m.materials.insert("S".into(), Material { e: 200000.0, g: 76923.0, nu: 0.3, weight_density: 0.0, fy: None });
    quad(&mut m, "Q1", ["A", "B", "E", "D"], 10.0, "S");
    let q1 = m.quads.get_mut("Q1").unwrap();
    (q1.kx_mod, q1.ky_mod) = (0.7, 0.7);
    quad(&mut m, "Q2", ["B", "C", "F", "E"], 8.0, "S");
    sup(&mut m, "A", "111111");
    sup(&mut m, "D", "111111");
    for (n, dof, p) in [("C", 0, 500.0), ("F", 1, -300.0), ("F", 2, 200.0), ("E", 5, 1e4)] {
        m.node_loads.push(NodeLoad { node: n.into(), dof, p, case: "L".into() });
    }
    pressure(&mut m, "Q1", 0.002, "P");
    pressure(&mut m, "Q2", -0.001, "P");
    m.combos.insert("C1".into(), Combo { factors: [("L".to_string(), 1.0), ("P".to_string(), 1.5)].into(), tags: vec![] });
    let res = analyze(&m, &Settings::default()).unwrap();
    let c = solved(&res, "C1");

    let disp = [
        ("B", [1.7313852666768899, 4.58759111882188, -8.831544035121302, -0.006010185036840386, 0.02000551918694045, 0.009216557021290964]),
        ("C", [9.44298295598264, 25.018394486451978, -48.15554117648027, 0.0022663079534663943, 0.04975904438644397, 0.026299563838738858]),
        ("E", [1.396136701777164, 3.694303760320885, -7.1123735241035675, -0.03607488937215432, -0.09641199618064217, 0.23618686897880253]),
        ("F", [6.618388598445192, 17.529313656277843, -33.74249038182871, 0.011232813763766454, 0.03951303500145044, 0.02273379539561479]),
    ];
    for (n, want) in disp {
        for (g, w) in c.displacements[n].iter().zip(want) {
            rel(*g, w, 1e-6, 1e-9 * 48.15554117648027);
        }
    }
    let rxn = [
        ("A", [380.8480646413346, 315.665339341986, -489.3720532340002, 31695.39430061071, -114340.25986342215, -53197.312615187846]),
        ("D", [-648.6480646463106, 599.664660663128, -894.8479467658893, -30761.875234188075, -95286.92380369516, -55543.57319881966]),
    ];
    for (n, want) in rxn {
        for (g, w) in c.reactions[n].iter().zip(want) {
            rel(*g, w, 1e-6, 1e-9 * 114340.25986342215);
        }
    }
    // No statics check here: PyNite's drilling spring is a spring to ground on each node's rotation
    // about the quad's normal, so the moment it takes (here from the moment at E) leaves the model;
    // PyNite's own statics table shows the same imbalance for this model.

    #[rustfmt::skip]
    let at: &[(&str, f64, f64, &str, &[f64], &[f64])] = &[
        ("Q1", 0.0, 0.0, "moment", &[357.5296578259675, 5.3683656612977515, -95.6563386276328], &[282.3472457950995, 75.31315118869753, -172.40803359606838]),
        ("Q1", 0.0, 0.0, "shear", &[0.29410130454913586, -0.046471466157801705], &[0.2766672346082119, -0.04046634557620233]),
        ("Q1", 0.0, 0.0, "membrane", &[0.046012770735448696, 0.013019897431792741, -0.03489274631140114], &[0.028828732839079607, 0.03159926493956896, -0.0371968809518695]),
        ("Q1", 1.0, 1.0, "moment", &[493.6183883926622, -32.44271527733321, -157.65422610420538], &[382.1720412053748, 147.24232895766576, -251.0546784842942]),
        ("Q1", 1.0, 1.0, "shear", &[0.38098855170317336, -0.06911521583696492], &[0.35840388120241834, -0.06018403204958698]),
        ("Q1", 1.0, 1.0, "membrane", &[0.15787561167016542, 0.023374007177385654, 0.00525214474932343], &[0.14239949544866393, 0.028570069208193848, -0.03562512677192794]),
        ("Q1", -1.0, 0.5, "moment", &[198.78805398050494, 85.96109581690332, -89.03886392603857], &[141.35757927204725, -2.7676086879151445, -136.84922412064992]),
        ("Q1", -1.0, 0.5, "shear", &[0.3373960193129109, -0.05394746265246507], &[0.31739547627721054, -0.04697628130003437]),
        ("Q1", -1.0, 0.5, "membrane", &[0.12555491968025612, 0.06940108682658917, -0.1189437935197417], &[0.07146322632338321, 0.12400634967540812, -0.11408294045796855]),
        ("Q2", 0.0, 0.0, "moment", &[212.14476307374102, 12.081645553615386, -107.57349082380027], &[134.33788282168248, 78.73744638411608, -146.2205780405554]),
        ("Q2", 0.0, 0.0, "shear", &[-0.5180975407271412, 0.21196461399016298], &[-0.4789286636152008, 0.1822753079496657]),
        ("Q2", 0.0, 0.0, "membrane", &[0.0505140685147222, 0.005168260646945437, -0.04597778492888277], &[0.023660971137965756, 0.03663089541340824, -0.047778942620930645]),
        ("Q2", 1.0, 1.0, "moment", &[-44.157807077727966, 27.07216677991726, -80.58270396892732], &[-73.87403593994414, 22.0772635610328, -49.175789267829096]),
        ("Q2", 1.0, 1.0, "shear", &[-0.5596144045538234, 0.24739779083022503], &[-0.5173067962002366, 0.21274545623798807]),
        ("Q2", 1.0, 1.0, "membrane", &[0.013962812747700674, -0.02039881490848921, -0.062312341270731736], &[-0.01598612677961458, 0.023053195908976427, -0.05307238757646763]),
        ("Q2", -1.0, 0.5, "moment", &[444.9942182346964, 50.13563405766233, -110.73513430583243], &[329.88896210737266, 79.48455584637917, -229.44205968217955]),
        ("Q2", -1.0, 0.5, "shear", &[-0.5385965333315518, 0.18995253909234305], &[-0.49787790456258973, 0.1633464044167513]),
        ("Q2", -1.0, 0.5, "membrane", &[0.04081669885199603, 0.022040379008480545, -0.03520879637851236], &[0.020922205008687973, 0.041670753564844204, -0.03364118248806325]),
    ];
    for (q, r, s, kind, local, global) in at {
        let v = res.quad(&m, "C1", q).unwrap();
        let get = |l: bool| -> Vec<f64> {
            match *kind {
                "moment" => v.moment(*r, *s, l).to_vec(),
                "shear" => v.shear(*r, *s, l).to_vec(),
                _ => v.membrane(*r, *s, l).to_vec(),
            }
        };
        let floor = 1e-9 * local.iter().chain(global.iter()).fold(0.0f64, |a, x| a.max(x.abs()));
        for (g, w) in get(true).iter().zip(*local) {
            rel(*g, *w, 1e-6, floor);
        }
        for (g, w) in get(false).iter().zip(*global) {
            rel(*g, *w, 1e-6, floor);
        }
    }
    // r and s are clamped to the element.
    let v = res.quad(&m, "C1", "Q1").unwrap();
    assert_eq!(v.moment(5.0, -9.0, true), v.moment(1.0, -1.0, true));
}

/// Simply supported square plate under uniform pressure on a 20 × 20 grid (edges held in DX, DY, DZ;
/// rotations free). Navier's series gives the centre deflection 0.00406·p·a⁴/D (Timoshenko).
/// DKMQ lands 0.11% above it on this grid, so the check is 0.5% (the brief allowed 2%).
#[test]
fn navier_simply_supported_square() {
    let (a, t, e, nu, p) = (1000.0, 10.0, 210000.0, 0.3, 0.01);
    let mut m = Model::default();
    mat(&mut m, "S", e, nu);
    let nodes = grid_model(a, a, a / 20.0, t, "S", &mut m);
    for (n, [x, y]) in &nodes {
        if *x == 0.0 || *x == a || *y == 0.0 || *y == a {
            sup(&mut m, n, "111000");
        }
    }
    let names: Vec<String> = m.quads.keys().cloned().collect();
    for q in names {
        pressure(&mut m, &q, p, DEFAULT_CASE);
    }
    let res = analyze(&m, &Settings::default()).unwrap();
    let c = solved(&res, "Combo 1");
    let centre = nodes.iter().find(|(_, [x, y])| *x == a / 2.0 && *y == a / 2.0).unwrap();
    assert_eq!(centre.0, "N221");
    let w = c.displacements[&centre.0][DZ];
    let d = e * t.powi(3) / (12.0 * (1.0 - nu * nu));
    let navier = 0.00406 * p * a.powi(4) / d;
    assert!((w / navier - 1.0).abs() < 0.005, "{w} vs Navier {navier}");
    // PyNite on the same model.
    rel(w, 2.11357823841133, 1e-6, 0.0);
    assert!(c.statics.relative < 1e-9, "{:?}", c.statics);
}

/// A 2000 × 500 plate strip (4 × 1 quads) with a beam along its y = 0 edge sharing the edge nodes,
/// simply supported at its short ends, under pressure.
fn stiffened_strip() -> Model {
    let mut m = Model::default();
    mat(&mut m, "S", 210000.0, 0.3);
    m.sections.insert("B".into(), Section { a: 2000.0, iy: 4e6, iz: 1e7, j: 1e5 });
    for k in 0..5 {
        let x = 500.0 * k as f64;
        node(&mut m, &format!("a{k}"), x, 0.0, 0.0);
        node(&mut m, &format!("b{k}"), x, 500.0, 0.0);
    }
    for k in 0..4 {
        let n = |s: &str, k: usize| format!("{s}{k}");
        let (i, j, mm, nn) = (n("a", k), n("a", k + 1), n("b", k + 1), n("b", k));
        quad(&mut m, &format!("P{k}"), [&i, &j, &mm, &nn], 8.0, "S");
        pressure(&mut m, &format!("P{k}"), -0.002, DEFAULT_CASE);
    }
    m.members.insert(
        "beam".into(),
        Member {
            i: "a0".into(),
            j: "a4".into(),
            material: "S".into(),
            section: "B".into(),
            rotation_deg: 0.0,
            local_y: None,
            releases: [false; 12],
            kind: Behaviour::Both,
            offset_i: [0.0; 3],
            offset_j: [0.0; 3],
        },
    );
    sup(&mut m, "a0", "111000");
    sup(&mut m, "b0", "011000");
    sup(&mut m, "a4", "011000");
    sup(&mut m, "b4", "011000");
    m.node_loads.push(NodeLoad { node: "b2".into(), dof: 2, p: -300.0, case: DEFAULT_CASE.into() });
    m
}

#[test]
fn quad_with_beam_stiffener() {
    let m = stiffened_strip();
    let res = analyze(&m, &Settings::default()).unwrap();
    let c = solved(&res, "Combo 1");
    assert!(c.statics.relative < 1e-9, "{:?}", c.statics);
    // Total load: pressure 0.002 × 2000 × 500 (along -Z, PyNite's sign: +p pushes along local +z = +Z)
    // plus 300 at b2, all taken by the four supports in Z.
    let fz: f64 = c.reactions.values().map(|r| r[DZ]).sum();
    rel(fz, 0.002 * 2000.0 * 500.0 + 300.0, 1e-9, 0.0);
    // The beam edge sags less than the free edge.
    let (wa, wb) = (c.displacements["a2"][DZ], c.displacements["b2"][DZ]);
    assert!(wa < 0.0 && wb < wa, "{wa} {wb}");
    // The beam was split at the plate's edge nodes and reports along its whole length.
    let v = res.member(&m, "Combo 1", "beam").unwrap();
    assert!((v.deflection(Axis::Z, 1000.0) - wa).abs() < 1e-9 * wa.abs());

    // Quad corners are not loose rotations: holding loose rotations changes nothing.
    let held = analyze(&m, &Settings { hold_loose_rotations: true, ..Settings::default() }).unwrap();
    assert_eq!(held, res);
}

/// An angle section of quads (flange in XY, web in XZ) cantilevered 2 m: the drilling springs leave
/// a residual over the statics limit, and the refusal says why.
#[test]
fn folded_shell_statics_residual_is_explained() {
    let mut m = Model::default();
    mat(&mut m, "S", 210000.0, 0.3);
    for i in 0..=10 {
        let x = 200.0 * i as f64;
        for (k, (y, z)) in [(200.0, 0.0), (100.0, 0.0), (0.0, 0.0), (0.0, 100.0), (0.0, 200.0)].into_iter().enumerate() {
            node(&mut m, &format!("n{i}_{k}"), x, y, z);
            if i == 0 {
                sup(&mut m, &format!("n0_{k}"), "111111");
            }
        }
    }
    for i in 0..10 {
        for k in 0..4 {
            let n = |a: usize, b: usize| format!("n{a}_{b}");
            quad(&mut m, &format!("q{i}_{k}"), [&n(i, k), &n(i + 1, k), &n(i + 1, k + 1), &n(i, k + 1)], 8.0, "S");
        }
    }
    m.node_loads.push(NodeLoad { node: "n10_2".into(), dof: DZ, p: -1000.0, case: DEFAULT_CASE.into() });
    let rel = solved(&analyze(&m, &Settings::default()).unwrap(), "Combo 1").statics.relative;
    assert!(rel > 1e-6 && rel < 1e-5, "{rel}");
    let strict = analyze(&m, &Settings { statics_is_error: true, ..Settings::default() }).unwrap();
    match &strict.combos["Combo 1"] {
        ComboOutcome::Failed(e @ StructError::Statics { shells: true, .. }) => assert!(e.to_string().contains("drilling springs"), "{e}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn warped_and_degenerate_quads() {
    let base = || {
        let mut m = Model::default();
        mat(&mut m, "S", 210000.0, 0.3);
        for (n, x, y) in [("1", 0.0, 0.0), ("2", 1000.0, 0.0), ("3", 1000.0, 1000.0), ("4", 0.0, 1000.0)] {
            node(&mut m, n, x, y, 0.0);
            sup(&mut m, n, "111000");
        }
        sup(&mut m, "1", "111111");
        quad(&mut m, "Q", ["1", "2", "3", "4"], 10.0, "S");
        pressure(&mut m, "Q", 0.01, DEFAULT_CASE);
        m
    };
    let invalid = |m: &Model, word: &str| match analyze(m, &Settings::default()) {
        Err(StructError::Invalid { what }) => assert!(what.contains(word), "{what}"),
        other => panic!("{other:?}"),
    };
    assert!(analyze(&base(), &Settings::default()).is_ok());

    // A warped quad (one corner lifted) is allowed, as PyNite allows it.
    let mut m = base();
    m.nodes.get_mut("3").unwrap().z = 50.0;
    let res = analyze(&m, &Settings::default()).unwrap();
    solved(&res, "Combo 1");

    // A bow-tie: corners 3 and 4 swapped.
    let mut m = base();
    let q = m.quads.get_mut("Q").unwrap();
    (q.m, q.n) = ("4".into(), "3".into());
    invalid(&m, "Q");
    // A corner pushed inside the opposite side (re-entrant, zero Jacobian at a Gauss point or worse).
    let mut m = base();
    m.nodes.insert("3".into(), Node { x: 100.0, y: 100.0, z: 0.0 });
    invalid(&m, "Q");
    // Three corners in a line.
    let mut m = base();
    m.nodes.insert("3".into(), Node { x: 2000.0, y: 0.0, z: 0.0 });
    invalid(&m, "Q");
    // A repeated node, coincident nodes.
    let mut m = base();
    m.quads.get_mut("Q").unwrap().n = "1".into();
    invalid(&m, "Q");
    let mut m = base();
    m.nodes.insert("4".into(), Node { x: 0.0, y: 0.0, z: 0.0 });
    invalid(&m, "Q");
    // Thickness, stiffness factors, material, nodes, names, pressures.
    for t in [0.0, -1.0, f64::NAN] {
        let mut m = base();
        m.quads.get_mut("Q").unwrap().t = t;
        invalid(&m, "Q");
    }
    let mut m = base();
    m.quads.get_mut("Q").unwrap().kx_mod = 0.0;
    invalid(&m, "Q");
    let mut m = base();
    m.quads.get_mut("Q").unwrap().ky_mod = 0.5;
    invalid(&m, "not supported yet");
    let mut m = base();
    m.quads.get_mut("Q").unwrap().material = "X".into();
    invalid(&m, "X");
    let mut m = base();
    m.materials.get_mut("S").unwrap().nu = 1.0;
    invalid(&m, "Poisson");
    let mut m = base();
    m.quads.get_mut("Q").unwrap().j = "9".into();
    invalid(&m, "9");
    let mut m = base();
    m.pressures[0].element = "Z".into();
    invalid(&m, "Z");
    let mut m = base();
    m.pressures[0].p = f64::INFINITY;
    invalid(&m, "finite");
    let mut m = base();
    m.springs.insert("Q".into(), Spring { i: "1".into(), j: "3".into(), k: 1.0, kind: Behaviour::Both });
    invalid(&m, "Q");

    // An unused pressure case is reported.
    let mut m = base();
    pressure(&mut m, "Q", 1.0, "Wind");
    assert_eq!(analyze(&m, &Settings::default()).unwrap().unused_cases, vec!["Wind".to_string()]);
}

#[test]
fn unsupported_plate_names_its_free_motion() {
    let mut m = Model::default();
    mat(&mut m, "S", 210000.0, 0.3);
    grid_model(1000.0, 1000.0, 500.0, 10.0, "S", &mut m);
    // Held in Z only: the plate can slide along X and Y and turn in its plane. (The turn is named
    // as a mechanism, not "spin about Z": PyNite's drilling spring holds each node's own rotation
    // about the normal to ground, so the nodes slide round without turning.)
    for n in ["N1", "N3", "N7", "N9"] {
        sup(&mut m, n, "001000");
    }
    let res = analyze(&m, &Settings::default()).unwrap();
    match res.combos.get("Combo 1") {
        Some(ComboOutcome::Failed(StructError::Unstable { motions })) => {
            let all: String = motions.iter().map(|x| x.description.clone()).collect::<Vec<_>>().join("; ");
            assert_eq!(motions.len(), 3, "{all}");
            assert!(all.contains("slide along"), "{all}");
        }
        other => panic!("{other:?}"),
    }
}
