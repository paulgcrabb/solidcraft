//! `simulation.structure.solve`: runs `solidcraft-structure` on a JSON model and reports, per
//! load combination, displacements, reactions, member stations, springs and shell forces.
//! `simulation.structure.modes`: the same model's natural frequencies and mode shapes.
//! `simulation.structure.pushover`: plastic hinges and the collapse load under a pushed combination.

use std::collections::BTreeMap;

use serde_json::Value;
use solidcraft_structure::{
    Axis, ComboOutcome, ComboResults, Control, GlobalDir, ModalSettings, Model, PlateView, PushStatus, PushoverSettings, QuadView, Results, Settings,
};

use super::CommandSpec;
use crate::params::bad;
use crate::schema::structure::{
    ComboOk, ComboOut, HingeOut, MassDirection, MemberOut, ModeOut, PushOk, PushOut, PushPointOut, PushStatusOut, ShellOut, ShellPointOut,
    StaticsOut, StationOut, StructureModesParams, StructureModesResult, StructurePushoverParams, StructurePushoverResult, StructureSolveParams,
    StructureSolveResult,
};
use crate::schema::{TypedContract, output_schema_for};
use crate::{EngineError, Result, Session};

const CMD: &str = "simulation.structure.solve";
const CONTRACT: TypedContract<StructureSolveParams> = TypedContract::new();
const MODES: &str = "simulation.structure.modes";
const MODES_CONTRACT: TypedContract<StructureModesParams> = TypedContract::new();
const PUSHOVER: &str = "simulation.structure.pushover";
const PUSHOVER_CONTRACT: TypedContract<StructurePushoverParams> = TypedContract::new();
/// Mode-shape node rows (modes x nodes) one result may hold.
const MAX_SHAPE_ROWS: usize = 1_000_000;

/// Member stations across all solved combinations that one result may hold.
const MAX_STATION_ROWS: usize = 1_000_000;
const UNITS: &str = "N, mm, MPa (N/mm2), N*mm; angles in radians";
const CONVENTIONS: &str = "Axial force is positive in compression. Member local axes follow PyNite (x from node i to node j; \
    default y and z from the member's rotation or local_y). shear_y/shear_z are along those axes, moment_y/moment_z about them. \
    Quad and plate forces are per unit length (membrane per unit area) in the element's local axes; plate Mxy follows plate \
    theory, which differs from PyNite by (1 - nu^2).";

pub static COMMANDS: &[CommandSpec] = &[CommandSpec::new(CMD, "Structural Solve", crate::checked!("simulation.structure.solve", run))
    .icon("measure")
    .noundo()
    .contract(&CONTRACT)
    .output(output_schema_for::<StructureSolveResult>)
    .params(
        "model: a JSON object {nodes: {name: {x, y, z}}, materials: {name: {e, g, nu, weight_density, fy?}}, sections: {name: {a, iy, \
         iz, j, zy?, zz?}}, members: {name: {i, j, material, section, rotation_deg?, local_y?, releases?, kind?, offset_i?, offset_j?}}, springs?, \
         quads?, plates?, supports: {node: [6 booleans]}, support_springs?, enforced?, node_loads, member_point_loads, \
         member_dist_loads, self_weight, pressures (each load names its `case`, default \"Case 1\"), combos: {name: {factors: \
         {case: factor}, tags?}}}; units N, mm, MPa, N*mm, weight_density in N/mm3. combos: names to solve (default all); \
         check_statics; hold_loose_rotations; p_delta (second-order analysis of the members, not with check_statics; a          combination at a buckling load fails); stations (default 11, 2..1001). Result: units, conventions, unused_cases and \
         combos: {name: {ok: {displacements, reactions, members: {name: {length, stations}}, springs, quads, plates, statics, \
         iterations, missing_cases}} | {error: message}}; missing_cases are cases a combination names that no load uses. A bad model is the command's error; a combination that cannot be solved (unstable, \
         not converged) is that combination's error. Read-only",
    ),
    CommandSpec::new(MODES, "Natural Frequencies", crate::checked!("simulation.structure.modes", run_modes))
        .icon("measure")
        .noundo()
        .contract(&MODES_CONTRACT)
        .output(output_schema_for::<StructureModesResult>)
        .params(
            "model: the JSON object simulation.structure.solve takes; modes (default 12, 1..200); mass_combo (default \"Combo 1\"): \
             the combination whose loads become mass, self-weight as each member's consistent mass and node and member loads in \
             mass_direction (X, Y or Z, default Z) as lumped mass, m = |F| / gravity; gravity (default 9806.65 mm/s2, so tonnes \
             and Hz); hold_loose_rotations. Springs, quads and plates add stiffness but no mass. Result: units, iterations and \
             modes: [{frequency (Hz), shape: {node: [DX, DY, DZ, RX, RY, RZ]}}], lowest first, each shape scaled to unit modal \
             mass and signed so its largest translation is positive. An unstable or massless model, or one asking for more modes \
             than it has masses for, is the command's error. Read-only",
        ),
    CommandSpec::new(PUSHOVER, "Pushover Analysis", crate::checked!("simulation.structure.pushover", run_pushover))
        .icon("measure")
        .noundo()
        .contract(&PUSHOVER_CONTRACT)
        .output(output_schema_for::<StructurePushoverResult>)
        .params(
            "model: the JSON object simulation.structure.solve takes, with fy on every member's material and the plastic moduli \
             zy, zz on its section; push_combo: the combination pushed, 0 to 1 times, in steps (default 100, 1..10000) onto each \
             primary combination (every other one, or those named in combos; a primary combination may have no factors); \
             max_retries (default 30); p_delta; control {node, dof 0..5, limit}: stop once |displacement| >= |limit|; \
             hold_loose_rotations; stations (default 11). Plastic hinges form at member piece ends on Orbison's yield surface \
             (fitted to wide-flange I-sections: only an approximation for tubes); quads, plates and springs stay elastic; \
             tension/compression-only members and springs and one-way support springs are not supported yet. Result: units, \
             conventions, unused_cases and combos: {name: {ok: {status (completed, control_limit or mechanism), load_factor, \
             points: [{load_factor, control}], hinges: [{member, x, step, load_factor}], state: the final state as solve reports \
             a combination}} | {error: message}}. Read-only",
        )];

fn quad_point(v: &QuadView, r: f64, s: f64) -> ShellPointOut {
    ShellPointOut { moment: v.moment(r, s), shear: v.shear(r, s), membrane: v.membrane(r, s) }
}

fn plate_point(v: &PlateView, x: f64, y: f64) -> ShellPointOut {
    ShellPointOut { moment: v.moment(x, y), shear: v.shear(x, y), membrane: v.membrane(x, y) }
}

fn combo_ok(results: &Results, name: &str, c: &ComboResults, n: usize) -> std::result::Result<ComboOk, String> {
    let e = |e: solidcraft_structure::StructError| e.to_string();
    let model = results.model();
    let mut members = BTreeMap::new();
    for m in model.members.keys() {
        let v = results.member(name, m).map_err(e)?;
        let len = v.length();
        let stations = (0..n)
            .map(|i| {
                let x = if i + 1 == n { len } else { len * i as f64 / (n - 1) as f64 };
                StationOut {
                    x,
                    axial: v.axial(x),
                    shear_y: v.shear(Axis::Y, x),
                    shear_z: v.shear(Axis::Z, x),
                    torque: v.torque(x),
                    moment_y: v.moment(Axis::Y, x),
                    moment_z: v.moment(Axis::Z, x),
                    dx: v.deflection(Axis::X, x),
                    dy: v.deflection(Axis::Y, x),
                    dz: v.deflection(Axis::Z, x),
                }
            })
            .collect();
        members.insert(m.clone(), MemberOut { length: len, stations });
    }
    let mut quads = BTreeMap::new();
    for q in model.quads.keys() {
        let v = results.quad(name, q).map_err(e)?;
        let corner = |r, s| quad_point(&v, r, s);
        let corners = [corner(-1.0, -1.0), corner(1.0, -1.0), corner(1.0, 1.0), corner(-1.0, 1.0)];
        quads.insert(q.clone(), ShellOut { centre: quad_point(&v, 0.0, 0.0), corners });
    }
    let mut plates = BTreeMap::new();
    for (p, def) in &model.plates {
        let v = results.plate(name, p).map_err(e)?;
        let at = |n: &str| model.nodes.get(n).map(|n| [n.x, n.y, n.z]).ok_or_else(|| format!("plate {p}: node {n} does not exist"));
        let (i, j, nn) = (at(&def.i)?, at(&def.j)?, at(&def.n)?);
        let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
        let (w, h) = (dist(i, j), dist(i, nn));
        let corner = |x, y| plate_point(&v, x, y);
        let corners = [corner(0.0, 0.0), corner(w, 0.0), corner(w, h), corner(0.0, h)];
        plates.insert(p.clone(), ShellOut { centre: plate_point(&v, w / 2.0, h / 2.0), corners });
    }
    Ok(ComboOk {
        displacements: c.displacements.clone(),
        reactions: c.reactions.clone(),
        members,
        springs: c.spring_axial.clone(),
        quads,
        plates,
        statics: StaticsOut { force: c.statics.force, moment: c.statics.moment, relative: c.statics.relative },
        iterations: c.iterations,
        missing_cases: c.missing_cases.clone(),
    })
}

/// A number that is not finite serialises as `null`; any `null` in an `ok` makes it an error.
fn has_null(v: &Value) -> bool {
    match v {
        Value::Null => true,
        Value::Array(a) => a.iter().any(has_null),
        Value::Object(o) => o.values().any(has_null),
        _ => false,
    }
}

fn run(_s: &mut Session, p: &Value) -> Result<Value> {
    let params: StructureSolveParams = serde_json::from_value(p.clone()).map_err(|e| bad(CMD, e.to_string()))?;
    let mut model: Model = serde_json::from_value(params.model).map_err(|e| bad(CMD, format!("model: {e}")))?;
    if let Some(names) = &params.combos {
        let all: Vec<String> = if model.combos.is_empty() { vec!["Combo 1".into()] } else { model.combos.keys().cloned().collect() };
        if names.is_empty() {
            return Err(bad(CMD, "combos: name at least one combination"));
        }
        if let Some(n) = names.iter().find(|n| !all.contains(n)) {
            return Err(bad(CMD, format!("combos: `{n}` is not a combination of the model (it has: {})", all.join(", "))));
        }
        // With none defined the solver's default "Combo 1" is the only one and is kept as is.
        model.combos.retain(|k, _| names.contains(k));
    }
    let n = params.stations.clamp(2, 1001);
    // About 250 bytes of JSON per station: refuse before solving rather than build a huge result.
    let rows = model.members.len().saturating_mul(n).saturating_mul(model.combos.len().max(1));
    if rows > MAX_STATION_ROWS {
        return Err(bad(
            CMD,
            format!(
                "the result would hold {rows} member stations (members x stations x combinations), more than {MAX_STATION_ROWS}; \
                 ask for fewer stations or combinations"
            ),
        ));
    }
    let settings = Settings {
        statics_is_error: params.check_statics,
        hold_loose_rotations: params.hold_loose_rotations,
        p_delta: params.p_delta,
        ..Settings::default()
    };
    let results = solidcraft_structure::analyze(&model, &settings).map_err(|e| bad(CMD, e.to_string()))?;
    let mut combos = BTreeMap::new();
    for (name, outcome) in &results.combos {
        let out = match outcome {
            ComboOutcome::Failed(e) => ComboOut::Error(e.to_string()),
            ComboOutcome::Solved(c) => match combo_ok(&results, name, c, n) {
                Ok(ok) => match serde_json::to_value(&ok) {
                    Ok(v) if has_null(&v) => ComboOut::Error("the results are not finite".into()),
                    Ok(_) => ComboOut::Ok(Box::new(ok)),
                    Err(e) => ComboOut::Error(e.to_string()),
                },
                Err(msg) => ComboOut::Error(msg),
            },
        };
        combos.insert(name.clone(), out);
    }
    let result =
        StructureSolveResult { units: UNITS.to_string(), conventions: CONVENTIONS.to_string(), combos, unused_cases: results.unused_cases.clone() };
    serde_json::to_value(result).map_err(|e| EngineError::Other(e.to_string()))
}

fn run_modes(_s: &mut Session, p: &Value) -> Result<Value> {
    let params: StructureModesParams = serde_json::from_value(p.clone()).map_err(|e| bad(MODES, e.to_string()))?;
    let model: Model = serde_json::from_value(params.model).map_err(|e| bad(MODES, format!("model: {e}")))?;
    let rows = model.nodes.len().saturating_mul(params.modes);
    if rows > MAX_SHAPE_ROWS {
        return Err(bad(
            MODES,
            format!("the result would hold {rows} mode-shape rows (modes x nodes), more than {MAX_SHAPE_ROWS}; ask for fewer modes"),
        ));
    }
    let settings = ModalSettings {
        modes: params.modes,
        mass_combo: params.mass_combo.unwrap_or_else(|| "Combo 1".into()),
        mass_direction: match params.mass_direction {
            MassDirection::X => GlobalDir::FX,
            MassDirection::Y => GlobalDir::FY,
            MassDirection::Z => GlobalDir::FZ,
        },
        gravity: params.gravity,
        hold_loose_rotations: params.hold_loose_rotations,
    };
    let found = solidcraft_structure::modes(&model, &settings).map_err(|e| bad(MODES, e.to_string()))?;
    let modes = found.frequencies.iter().zip(found.shapes).map(|(f, shape)| ModeOut { frequency: *f, shape }).collect();
    let result =
        StructureModesResult { units: "Hz; shapes in mm and radians per unit modal mass (tonnes)".into(), modes, iterations: found.iterations };
    let v = serde_json::to_value(result).map_err(|e| EngineError::Other(e.to_string()))?;
    if has_null(&v) {
        return Err(bad(MODES, "the results are not finite"));
    }
    Ok(v)
}

fn run_pushover(_s: &mut Session, p: &Value) -> Result<Value> {
    let params: StructurePushoverParams = serde_json::from_value(p.clone()).map_err(|e| bad(PUSHOVER, e.to_string()))?;
    let mut model: Model = serde_json::from_value(params.model).map_err(|e| bad(PUSHOVER, format!("model: {e}")))?;
    if let Some(names) = &params.combos {
        if names.is_empty() {
            return Err(bad(PUSHOVER, "combos: name at least one combination"));
        }
        if let Some(n) = names.iter().find(|n| !model.combos.contains_key(*n) || **n == params.push_combo) {
            return Err(bad(PUSHOVER, format!("combos: `{n}` is not a primary combination of the model")));
        }
        model.combos.retain(|k, _| names.contains(k) || *k == params.push_combo);
    }
    let n = params.stations.clamp(2, 1001);
    let primaries = model.combos.len().saturating_sub(1).max(1);
    let rows = model.members.len().saturating_mul(n).saturating_add(params.steps.saturating_add(2)).saturating_mul(primaries);
    if rows > MAX_STATION_ROWS {
        return Err(bad(
            PUSHOVER,
            format!(
                "the result would hold {rows} member stations and push points, more than {MAX_STATION_ROWS}; ask for fewer \
                 stations, steps or combinations"
            ),
        ));
    }
    let settings = PushoverSettings {
        push_combo: params.push_combo,
        steps: params.steps,
        max_retries: params.max_retries,
        p_delta: params.p_delta,
        control: params.control.map(|c| Control { node: c.node, dof: c.dof, limit: c.limit }),
        combo_tags: None,
        hold_loose_rotations: params.hold_loose_rotations,
    };
    let found = solidcraft_structure::pushover(&model, &settings).map_err(|e| bad(PUSHOVER, e.to_string()))?;
    let results = &found.results;
    let mut combos = BTreeMap::new();
    for (name, outcome) in &results.combos {
        let out = match (outcome, found.curves.get(name)) {
            (ComboOutcome::Failed(e), _) => PushOut::Error(e.to_string()),
            (ComboOutcome::Solved(_), None) => PushOut::Error("no push was recorded".into()),
            (ComboOutcome::Solved(c), Some(curve)) => match combo_ok(results, name, c, n) {
                Ok(state) => {
                    let ok = PushOk {
                        status: match curve.status {
                            PushStatus::Completed => PushStatusOut::Completed,
                            PushStatus::ControlLimit => PushStatusOut::ControlLimit,
                            PushStatus::Mechanism => PushStatusOut::Mechanism,
                        },
                        load_factor: curve.load_factor,
                        points: curve.points.iter().map(|q| PushPointOut { load_factor: q.load_factor, control: q.control }).collect(),
                        hinges: curve
                            .hinges
                            .iter()
                            .map(|h| HingeOut { member: h.member.clone(), x: h.x, step: h.step, load_factor: h.load_factor })
                            .collect(),
                        state,
                    };
                    match serde_json::to_value(&ok) {
                        Ok(v) if has_null(&v["state"]) => PushOut::Error("the results are not finite".into()),
                        Ok(_) => PushOut::Ok(Box::new(ok)),
                        Err(e) => PushOut::Error(e.to_string()),
                    }
                }
                Err(msg) => PushOut::Error(msg),
            },
        };
        combos.insert(name.clone(), out);
    }
    let result = StructurePushoverResult {
        units: UNITS.to_string(),
        conventions: CONVENTIONS.to_string(),
        combos,
        unused_cases: results.unused_cases.clone(),
    };
    serde_json::to_value(result).map_err(|e| EngineError::Other(e.to_string()))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    const CMD: &str = "simulation.structure.solve";
    use super::{MODES, PUSHOVER};

    fn cantilever() -> Value {
        json!({
            "nodes": {"A": {"x": 0, "y": 0, "z": 0}, "B": {"x": 1000, "y": 0, "z": 0}},
            "materials": {"S": {"e": 200000.0, "g": 80000.0, "nu": 0.3, "weight_density": 0.0}},
            "sections": {"R": {"a": 1000.0, "iy": 8.0e4, "iz": 8.0e4, "j": 1.6e5}},
            "members": {"M": {"i": "A", "j": "B", "material": "S", "section": "R"}},
            "supports": {"A": [true, true, true, true, true, true]},
            "node_loads": [{"node": "B", "dof": 2, "p": -100.0}]
        })
    }

    #[test]
    fn solves_cantilever_json() {
        let mut s = Session::default();
        let r = s.execute(CMD, &json!({"model": cantilever()})).unwrap();
        let ok = &r["combos"]["Combo 1"]["ok"];
        let dz = ok["displacements"]["B"][2].as_f64().unwrap();
        let expected = -100.0 * 1000f64.powi(3) / (3.0 * 200000.0 * 8.0e4);
        assert!((dz - expected).abs() <= 1e-6 * expected.abs(), "{dz} != {expected}");
        assert_eq!(ok["members"]["M"]["stations"].as_array().unwrap().len(), 11);
        assert!(r["conventions"].as_str().unwrap().contains("positive in compression"));
    }

    #[test]
    fn per_combo_error_reported() {
        // A tension-only tie holds B along X; everything else at B is supported. Pulled, the tie
        // carries the load; pushed, it goes slack and B moves freely along X: that combination alone
        // is an error, the other still solves.
        let mut m = cantilever();
        m["members"]["M"]["kind"] = json!("TensionOnly");
        m["supports"]["B"] = json!([false, true, true, true, true, true]);
        m["node_loads"] = json!([{"node": "B", "dof": 0, "p": 100.0}]);
        m["combos"] = json!({"pull": {"factors": {"Case 1": 1.0}}, "push": {"factors": {"Case 1": -1.0}}});
        let mut s = Session::default();
        let r = s.execute(CMD, &json!({"model": m})).unwrap();
        let dx = r["combos"]["pull"]["ok"]["displacements"]["B"][0].as_f64().unwrap();
        let expected = 100.0 * 1000.0 / (200000.0 * 1000.0);
        assert!((dx - expected).abs() <= 1e-6 * expected, "{dx} != {expected}: {r}");
        assert!(r["combos"]["push"]["error"].as_str().unwrap().contains("moves freely: B (DX)"), "{r}");
        assert!(r["combos"]["push"].get("ok").is_none());
    }

    /// The cantilever pushed along its axis: P-Delta sways it more under the same side load, and
    /// past the buckling load (pi^2 EI / 4L^2 = 39.5 kN) that combination fails.
    #[test]
    fn p_delta_amplifies_and_refuses_buckling() {
        let mut m = cantilever();
        m["node_loads"] = json!([{"node": "B", "dof": 2, "p": -100.0}, {"node": "B", "dof": 0, "p": -10000.0, "case": "N"}]);
        m["combos"] = json!({"service": {"factors": {"Case 1": 1.0, "N": 1.0}}, "crush": {"factors": {"Case 1": 1.0, "N": 10.0}}});
        let mut s = Session::default();
        let dz = |r: &Value| r["combos"]["service"]["ok"]["displacements"]["B"][2].as_f64().unwrap();
        let lin = s.execute(CMD, &json!({"model": m, "combos": ["service"]})).unwrap();
        let pd = s.execute(CMD, &json!({"model": m, "p_delta": true})).unwrap();
        // Amplification about 1 / (1 - N / N_cr) = 1.34.
        let amp = dz(&pd) / dz(&lin);
        assert!((1.25..1.45).contains(&amp), "{amp}");
        assert!(pd["combos"]["crush"]["error"].as_str().unwrap().contains("buckling load"), "{pd}");
        let both = s.execute(CMD, &json!({"model": m, "p_delta": true, "check_statics": true}));
        assert!(both.is_err_and(|e| e.to_string().contains("P-Delta")));
    }

    /// The cantilever with a 100 N tip weight as its only mass (m = 100 / 9806.65 t): its first two
    /// modes bend at sqrt(3EI / L^3 / m) / 2 pi, in Y and Z.
    #[test]
    fn modes_of_a_tip_mass() {
        let mut s = Session::default();
        let r = s.execute(MODES, &json!({"model": cantilever(), "modes": 2})).unwrap();
        let m = 100.0 / 9806.65;
        let want = (3.0 * 200000.0 * 8.0e4 / 1000f64.powi(3) / m).sqrt() / (2.0 * std::f64::consts::PI);
        for mode in r["modes"].as_array().unwrap() {
            let f = mode["frequency"].as_f64().unwrap();
            assert!((f / want - 1.0).abs() < 1e-6, "{f} vs {want}");
            assert_eq!(mode["shape"]["A"], json!([0.0, 0.0, 0.0, 0.0, 0.0, 0.0]));
        }
        let bad = s.execute(MODES, &json!({"model": cantilever(), "modes": 0}));
        assert!(bad.is_err_and(|e| e.to_string().contains("modes must be")));
        let bad = s.execute(MODES, &json!({"model": cantilever(), "mass_direction": "X"}));
        assert!(bad.is_err_and(|e| e.to_string().contains("massless")), "a load in Z gives no mass in X");
    }

    /// The cantilever with fy and plastic moduli, pushed sideways at the tip: the base yields at
    /// fy Zz / L (pure bending), which is also its collapse.
    #[test]
    fn pushover_finds_the_cantilever_collapse() {
        let mut m = cantilever();
        m["materials"]["S"]["fy"] = json!(250.0);
        m["sections"]["R"]["zy"] = json!(1.2e4);
        m["sections"]["R"]["zz"] = json!(1.2e4);
        let collapse = 250.0 * 1.2e4 / 1000.0;
        m["node_loads"] = json!([{"node": "B", "dof": 1, "p": 1.25 * collapse, "case": "Side"}]);
        m["combos"] = json!({"gravity": {"factors": {}}, "side": {"factors": {"Side": 1.0}}});
        let mut s = Session::default();
        let params = json!({"model": m, "push_combo": "side", "steps": 20, "control": {"node": "B", "dof": 1, "limit": 1e6}});
        let r = s.execute(PUSHOVER, &params).unwrap();
        let ok = &r["combos"]["gravity"]["ok"];
        assert_eq!(ok["status"], "mechanism", "{r}");
        assert!((ok["load_factor"].as_f64().unwrap() - 0.8).abs() < 1e-9, "{r}");
        assert_eq!(ok["hinges"][0]["member"], "M");
        assert_eq!(ok["hinges"][0]["x"], 0.0);
        assert!(ok["points"][1]["control"].as_f64().unwrap() > 0.0, "{r}");
        let mz = ok["state"]["members"]["M"]["stations"][0]["moment_z"].as_f64().unwrap();
        assert!((mz.abs() - 250.0 * 1.2e4).abs() < 1e-6 * 3e6, "{mz}");
        assert!(r["combos"].get("side").is_none(), "the push is not a primary combination");
        let no_fy = s.execute(PUSHOVER, &json!({"model": cantilever(), "push_combo": "Combo 1"}));
        assert!(no_fy.is_err(), "no combinations, no fy");
        let wrong = s.execute(PUSHOVER, &json!({"model": m, "push_combo": "side", "combos": ["side"]}));
        assert!(wrong.is_err_and(|e| e.to_string().contains("primary")));
    }

    #[test]
    fn missing_cases_reported() {
        let mut m = cantilever();
        m["combos"] = json!({"c": {"factors": {"Case 1": 1.0, "Wind": 1.0}}});
        let mut s = Session::default();
        let r = s.execute(CMD, &json!({"model": m})).unwrap();
        assert_eq!(r["combos"]["c"]["ok"]["missing_cases"], json!(["Wind"]), "{r}");
    }

    #[test]
    fn combo_filter_and_stations() {
        let mut m = cantilever();
        m["combos"] = json!({"a": {"factors": {"Case 1": 1.0}}, "b": {"factors": {"Case 1": 2.0}}});
        let mut s = Session::default();
        let r = s.execute(CMD, &json!({"model": m, "combos": ["b"], "stations": 3})).unwrap();
        assert!(r["combos"].get("a").is_none());
        assert_eq!(r["combos"]["b"]["ok"]["members"]["M"]["stations"].as_array().unwrap().len(), 3);
        let r = s.execute(CMD, &json!({"model": cantilever(), "stations": 0})).unwrap();
        assert_eq!(r["combos"]["Combo 1"]["ok"]["members"]["M"]["stations"].as_array().unwrap().len(), 2);
        let r = s.execute(CMD, &json!({"model": cantilever(), "stations": 5000})).unwrap();
        assert_eq!(r["combos"]["Combo 1"]["ok"]["members"]["M"]["stations"].as_array().unwrap().len(), 1001);
    }

    #[test]
    fn oversized_result_refused() {
        // 1000 combinations x 1 member x 1001 stations is just over the 1 000 000 cap.
        let mut m = cantilever();
        m["combos"] = (0..1000).map(|i| (format!("c{i}"), json!({"factors": {"Case 1": 1.0}}))).collect();
        let mut s = Session::default();
        let e = s.execute(CMD, &json!({"model": m, "stations": 1001})).unwrap_err().to_string();
        assert!(e.contains("fewer stations"), "{e}");
    }

    #[test]
    fn plate_forces_at_centre_and_corners() {
        // A pin-supported square plate under pressure: centre and four corners, all finite,
        // and the pressure's total comes back as the corner reactions.
        let model = json!({
            "nodes": {"i": {"x": 0, "y": 0, "z": 0}, "j": {"x": 1000, "y": 0, "z": 0},
                      "m": {"x": 1000, "y": 1000, "z": 0}, "n": {"x": 0, "y": 1000, "z": 0}},
            "materials": {"S": {"e": 200000.0, "g": 80000.0, "nu": 0.3, "weight_density": 0.0}},
            "sections": {},
            "members": {},
            "plates": {"P": {"i": "i", "j": "j", "m": "m", "n": "n", "t": 10.0, "material": "S"}},
            "supports": {"i": [true, true, true, false, false, false], "j": [true, true, true, false, false, false],
                         "m": [true, true, true, false, false, false], "n": [true, true, true, false, false, false]},
            "pressures": [{"element": "P", "p": 0.01}]
        });
        let mut s = Session::default();
        let r = s.execute(CMD, &json!({"model": model})).unwrap();
        let ok = &r["combos"]["Combo 1"]["ok"];
        let p = &ok["plates"]["P"];
        assert_eq!(p["corners"].as_array().unwrap().len(), 4, "{r}");
        assert!(p["centre"]["moment"][0].as_f64().unwrap().abs() > 0.0, "{r}");
        let fz: f64 = ["i", "j", "m", "n"].iter().map(|n| ok["reactions"][n][2].as_f64().unwrap()).sum();
        assert!((fz.abs() - 0.01 * 1000.0 * 1000.0).abs() <= 1e-6 * 1e4, "{fz}: {r}");
    }

    #[test]
    fn invalid_model_is_command_error() {
        let mut s = Session::default();
        assert!(s.execute(CMD, &json!({"model": {"nodes": 5}})).is_err());
        let mut m = cantilever();
        m["members"]["M"]["j"] = json!("nowhere");
        assert!(s.execute(CMD, &json!({"model": m})).is_err());
        assert!(s.execute(CMD, &json!({"model": cantilever(), "combos": ["zzz"]})).is_err());
    }
}
