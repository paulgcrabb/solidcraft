//! Reference cases: every folder in `tests/oracle/` holds a `model.json` (our `Model`) and an
//! `expected.json` that `tools/pynite-oracle/solve.py` wrote by running PyNite 3.2.1 on it; where the
//! file says `"fixed": true`, PyNite ran with the port's corrections (`pynite_fixes.py`), because stock
//! PyNite is wrong there (modal torsional mass, a split member's varying load, pushover).
//! Each case is analysed and every number compared to 1e-6 relative, with an absolute floor of
//! 1e-9 x the case's largest value of that quantity. The first mismatch is named.
//!
//! Deliberate differences from PyNite (documented, never loosened here): the oracle leaves out the
//! plate twisting moment Mxy and the plate shears (this port recovers Mxy with plate theory, not
//! PyNite's 1/(1 - nu^2) over-report); member stations avoid interior split nodes; every case is
//! fully restrained (this port refuses singular structures).

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::path::Path;

use serde_json::Value;
use solidcraft_structure::*;

const TOL: f64 = 1e-6;
const STATIONS: usize = 11;

/// The worst comparison of the case being run, for the per-case report: the relative error
/// |got - want| / max(|want|, floor / TOL) (the test passes while it is at most TOL), where it was,
/// and how many numbers were compared.
#[derive(Clone, Default)]
struct Worst {
    rel: f64,
    at: String,
    count: usize,
}

thread_local! {
    static WORST: RefCell<Worst> = RefCell::new(Worst::default());
}

fn note(rel: f64, at: impl FnOnce() -> String) {
    WORST.with(|w| {
        let mut w = w.borrow_mut();
        w.count += 1;
        if !(rel <= w.rel) {
            w.rel = rel;
            w.at = at();
        }
    });
}

struct Check {
    case: String,
    combo: String,
    /// Largest |value| per quantity over the whole expected file.
    scale: BTreeMap<String, f64>,
}

impl Check {
    fn num(&self, item: &str, qty: &str, got: f64, want: f64) -> Result<(), String> {
        let floor = 1e-9 * self.scale.get(qty).copied().unwrap_or(0.0);
        let denom = want.abs().max(floor / TOL);
        let rel = if denom > 0.0 { (got - want).abs() / denom } else { (got - want).abs() };
        note(rel, || format!("combo {}, {item}, {qty}", self.combo));
        if (got - want).abs() <= (TOL * want.abs()).max(floor) {
            return Ok(());
        }
        Err(format!("case {}, combo {}, {item}, {qty}: got {got}, want {want}", self.case, self.combo))
    }

    fn list(&self, item: &str, qty: &str, got: &[f64], want: &Value) -> Result<(), String> {
        let want = want.as_array().ok_or_else(|| format!("{item} {qty}: not a list"))?;
        if got.len() != want.len() {
            return Err(format!("case {}, combo {}, {item}, {qty}: {} values, want {}", self.case, self.combo, got.len(), want.len()));
        }
        for (k, (g, w)) in got.iter().zip(want).enumerate() {
            self.num(&format!("{item}[{k}]"), qty, *g, w.as_f64().ok_or("not a number")?)?;
        }
        Ok(())
    }
}

/// Largest absolute number under `v`.
fn max_abs(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap_or(0.0).abs(),
        Value::Array(a) => a.iter().map(max_abs).fold(0.0, f64::max),
        Value::Object(o) => o.values().map(max_abs).fold(0.0, f64::max),
        _ => 0.0,
    }
}

fn scales(combos: &serde_json::Map<String, Value>) -> BTreeMap<String, f64> {
    let mut scale: BTreeMap<String, f64> = BTreeMap::new();
    let mut note = |q: String, x: f64| {
        let e = scale.entry(q).or_insert(0.0);
        *e = e.max(x);
    };
    for c in combos.values() {
        for (group, v) in c.as_object().into_iter().flatten() {
            if group == "displacements" || group == "reactions" {
                // Translations vs rotations, forces vs moments: different units, separate floors.
                let (lo, hi) = if group == "displacements" { ("translation", "rotation") } else { ("force", "moment") };
                for node in v.as_object().into_iter().flat_map(|m| m.values()) {
                    for (k, x) in node.as_array().into_iter().flatten().enumerate() {
                        note(format!("{group}.{}", if k < 3 { lo } else { hi }), max_abs(x));
                    }
                }
                continue;
            }
            for items in v.as_object().into_iter().flat_map(|m| m.values()) {
                for (q, x) in items.as_object().into_iter().flatten() {
                    if q != "points" {
                        note(format!("{group}.{q}"), max_abs(x));
                    }
                }
            }
        }
    }
    // Member results share floors by unit, as node results do: a quantity that is zero all through a case (the
    // out-of-plane shear of a planar frame) is round-off in both solvers, not a value to compare at 1e-9 of itself.
    for family in [["axial", "shear_y", "shear_z"], ["moment_y", "moment_z", "torque"], ["defl_x", "defl_y", "defl_z"]] {
        let keys: Vec<String> = family.iter().map(|q| format!("members.{q}")).collect();
        let top = keys.iter().filter_map(|k| scale.get(k)).copied().fold(0.0, f64::max);
        for k in &keys {
            if let Some(s) = scale.get_mut(k) {
                *s = top;
            }
        }
    }
    scale
}

fn run_case(dir: &Path) -> Result<(), String> {
    let case = dir.file_name().and_then(|s| s.to_str()).unwrap_or("?").to_string();
    let read = |f: &str| std::fs::read_to_string(dir.join(f)).map_err(|e| format!("{case}/{f}: {e}"));
    let model: Model = serde_json::from_str(&read("model.json")?).map_err(|e| format!("{case}/model.json: {e}"))?;
    let expected: Value = serde_json::from_str(&read("expected.json")?).map_err(|e| format!("{case}/expected.json: {e}"))?;
    if expected["source"] != "PyNite 3.2.1" {
        return Err(format!("{case}: expected.json is not from PyNite 3.2.1"));
    }
    if expected["analysis"] == "Modal" {
        return run_modal(&case, &model, &expected);
    }
    let results = if expected["analysis"] == "Pushover" {
        run_pushover(&case, &model, &expected)?
    } else {
        let settings = Settings { p_delta: expected["analysis"] == "P-Delta", ..Settings::default() };
        analyze(&model, &settings).map_err(|e| format!("{case}: analyze: {e}"))?
    };
    let combos = expected["combos"].as_object().ok_or("no combos")?;
    let mut scale = scales(combos);
    // Unit-consistent floors: a moment is compared no finer than the largest force times the model's
    // size, a rotation no finer than the largest translation over it, so a quantity that is round-off
    // in both solvers (a held twist under in-plane loads) is not compared at 1e-9 of itself.
    let l_ref = {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for n in model.nodes.values() {
            for (k, v) in [n.x, n.y, n.z].into_iter().enumerate() {
                lo[k] = lo[k].min(v);
                hi[k] = hi[k].max(v);
            }
        }
        (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt().max(1.0)
    };
    for (moment, force, times) in [("reactions.moment", "reactions.force", true), ("displacements.rotation", "displacements.translation", false)] {
        let f = scale.get(force).copied().unwrap_or(0.0);
        let floor = if times { f * l_ref } else { f / l_ref };
        let e = scale.entry(moment.to_string()).or_insert(0.0);
        *e = e.max(floor);
    }
    if results.combos.len() != combos.len() {
        return Err(format!("{case}: {} combos solved, expected has {}", results.combos.len(), combos.len()));
    }
    for (name, want) in combos {
        let ck = Check { case: case.clone(), combo: name.clone(), scale: scale.clone() };
        let got = match results.combos.get(name) {
            Some(ComboOutcome::Solved(c)) => c,
            other => return Err(format!("{case}, combo {name}: {other:?}")),
        };
        for (field, map) in [("displacements", &got.displacements), ("reactions", &got.reactions)] {
            let w = want[field].as_object().ok_or(format!("no {field}"))?;
            if w.len() != map.len() {
                return Err(format!("case {case}, combo {name}, {field}: {} nodes, want {}", map.len(), w.len()));
            }
            for (node, wv) in w {
                let g = map.get(node).ok_or(format!("case {case}, combo {name}: no {field} for node {node}"))?;
                let (lo, hi) = if field == "displacements" { ("translation", "rotation") } else { ("force", "moment") };
                let wv = wv.as_array().ok_or("node values not a list")?;
                if g.len() != wv.len() {
                    return Err(format!("case {case}, combo {name}, node {node}, {field}: {} values, want {}", g.len(), wv.len()));
                }
                for (k, (a, b)) in g.iter().zip(wv).enumerate() {
                    let qty = format!("{field}.{}", if k < 3 { lo } else { hi });
                    ck.num(&format!("node {node}[{k}]"), &qty, *a, b.as_f64().ok_or("not a number")?)?;
                }
            }
        }
        for (kind, have, got_names) in [
            ("members", &want["members"], model.members.keys().collect::<Vec<_>>()),
            ("quads", &want["quads"], model.quads.keys().collect()),
            ("plates", &want["plates"], model.plates.keys().collect()),
        ] {
            let w: Vec<&String> = have.as_object().map(|o| o.keys().collect()).unwrap_or_default();
            let mut a = got_names;
            let mut b = w;
            a.sort();
            b.sort();
            if a != b {
                return Err(format!("case {case}, combo {name}: expected.json {kind} differ from the model's ({} vs {})", b.len(), a.len()));
            }
        }
        for (mname, wv) in want["members"].as_object().into_iter().flatten() {
            let v = results.member(name, mname).map_err(|e| format!("{case} {name} {mname}: {e}"))?;
            let l = v.length();
            let at = |f: &dyn Fn(f64) -> f64| -> Vec<f64> { (0..STATIONS).map(|k| f(l * k as f64 / (STATIONS - 1) as f64)).collect() };
            let item = format!("member {mname}");
            ck.list(&item, "members.axial", &at(&|x| v.axial(x)), &wv["axial"])?;
            ck.list(&item, "members.shear_y", &at(&|x| v.shear(Axis::Y, x)), &wv["shear_y"])?;
            ck.list(&item, "members.shear_z", &at(&|x| v.shear(Axis::Z, x)), &wv["shear_z"])?;
            ck.list(&item, "members.moment_y", &at(&|x| v.moment(Axis::Y, x)), &wv["moment_y"])?;
            ck.list(&item, "members.moment_z", &at(&|x| v.moment(Axis::Z, x)), &wv["moment_z"])?;
            ck.list(&item, "members.torque", &at(&|x| v.torque(x)), &wv["torque"])?;
            ck.list(&item, "members.defl_x", &at(&|x| v.deflection(Axis::X, x)), &wv["defl_x"])?;
            ck.list(&item, "members.defl_y", &at(&|x| v.deflection(Axis::Y, x)), &wv["defl_y"])?;
            ck.list(&item, "members.defl_z", &at(&|x| v.deflection(Axis::Z, x)), &wv["defl_z"])?;
        }
        for (qname, wv) in want["quads"].as_object().into_iter().flatten() {
            let v = results.quad(name, qname).map_err(|e| format!("{case} {name} {qname}: {e}"))?;
            for (k, p) in wv["points"].as_array().ok_or("no points")?.iter().enumerate() {
                let (r, s) = (p[0].as_f64().ok_or("point")?, p[1].as_f64().ok_or("point")?);
                let item = format!("quad {qname} point {k}");
                ck.list(&item, "quads.moment", &v.moment(r, s), &wv["moment"][k])?;
                ck.list(&item, "quads.shear", &v.shear(r, s), &wv["shear"][k])?;
                ck.list(&item, "quads.membrane", &v.membrane(r, s), &wv["membrane"][k])?;
            }
        }
        for (pname, wv) in want["plates"].as_object().into_iter().flatten() {
            let v = results.plate(name, pname).map_err(|e| format!("{case} {name} {pname}: {e}"))?;
            for (k, p) in wv["points"].as_array().ok_or("no points")?.iter().enumerate() {
                let (x, y) = (p[0].as_f64().ok_or("point")?, p[1].as_f64().ok_or("point")?);
                let item = format!("plate {pname} point {k}");
                // Mx, My only: Mxy differs by design (see the module note).
                ck.list(&item, "plates.moment", v.moment(x, y).get(..2).unwrap_or(&[]), &wv["moment"][k])?;
                ck.list(&item, "plates.membrane", &v.membrane(x, y), &wv["membrane"][k])?;
            }
        }
    }
    Ok(())
}

/// A pushover case: the final load factor and the control displacement after every step (1e-6 of
/// its largest), then the final state like any other case.
fn run_pushover(case: &str, model: &Model, expected: &Value) -> Result<Results, String> {
    let p = &expected["pushover"];
    let control = p["control"].as_object().map(|c| Control {
        node: c["node"].as_str().unwrap_or_default().to_string(),
        dof: c["dof"].as_u64().unwrap_or(0) as usize,
        limit: f64::MAX,
    });
    let settings = PushoverSettings {
        push_combo: p["push_combo"].as_str().ok_or("no push_combo")?.to_string(),
        steps: p["steps"].as_u64().ok_or("no steps")? as usize,
        max_retries: p["max_retries"].as_u64().unwrap_or(30) as u32,
        p_delta: p["p_delta"].as_bool().unwrap_or(false),
        control,
        combo_tags: None,
        hold_loose_rotations: false,
    };
    let r = pushover(model, &settings).map_err(|e| format!("{case}: pushover: {e}"))?;
    for (name, lf) in expected["load_factor"].as_object().ok_or("no load_factor")? {
        let curve = r.curves.get(name).ok_or_else(|| format!("{case}, combo {name}: no curve ({:?})", r.results.combos.get(name)))?;
        let lf = lf.as_f64().ok_or("load factor")?;
        if let Some(want) = expected["curve"][name].as_array() {
            let got: Vec<f64> = curve.points.iter().skip(1).map(|q| q.control.unwrap_or(f64::NAN)).collect();
            let big = want.iter().filter_map(Value::as_f64).fold(0.0_f64, |a, x| a.max(x.abs()));
            for (k, (g, w)) in got.iter().zip(want).enumerate() {
                let w = w.as_f64().ok_or("curve value")?;
                note(if big > 0.0 { (g - w).abs() / big } else { (g - w).abs() }, || format!("combo {name}, control after step {}", k + 1));
                if !((g - w).abs() <= 1e-6 * big) {
                    return Err(format!("MISMATCH case {case}, combo {name}, step {}: control {g}, want {w}", k + 1));
                }
            }
            if got.len() != want.len() {
                return Err(format!("case {case}, combo {name}: {} steps, want {}", got.len(), want.len()));
            }
        }
        note((curve.load_factor - lf).abs(), || format!("combo {name}, load factor"));
        if (curve.load_factor - lf).abs() > 1e-9 {
            return Err(format!("MISMATCH case {case}, combo {name}: load factor {}, want {lf} ({:?})", curve.load_factor, curve.status));
        }
        if let Some(want) = expected["status"][name].as_str() {
            let got = format!("{:?}", curve.status);
            if got != want {
                return Err(format!("MISMATCH case {case}, combo {name}: status {got}, want {want}"));
            }
        }
        if let Some(want) = expected["hinges"][name].as_array() {
            let got = &curve.hinges;
            if got.len() != want.len() {
                return Err(format!("MISMATCH case {case}, combo {name}: {} hinges, want {} ({got:?})", got.len(), want.len()));
            }
            for (k, (h, w)) in got.iter().zip(want).enumerate() {
                let (wm, wx, ws, wl) = (
                    w["member"].as_str().unwrap_or(""),
                    w["x"].as_f64().unwrap_or(f64::NAN),
                    w["step"].as_u64(),
                    w["load_factor"].as_f64().unwrap_or(f64::NAN),
                );
                let len = model
                    .members
                    .get(wm)
                    .and_then(|m| Some((model.nodes.get(&m.i)?, model.nodes.get(&m.j)?)))
                    .map_or(1.0, |(a, b)| ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt());
                note((h.load_factor - wl).abs() / wl.abs().max(1e-3), || format!("combo {name}, hinge {} load factor", k + 1));
                if h.member != wm
                    || (h.x - wx).abs() > 1e-6 * len
                    || Some(h.step as u64) != ws
                    || (h.load_factor - wl).abs() > 1e-6 * wl.abs().max(1e-3)
                {
                    return Err(format!("MISMATCH case {case}, combo {name}, hinge {}: got {h:?}, want {w}", k + 1));
                }
            }
        }
    }
    Ok(r.results)
}

/// A modal case: every frequency to 1e-6, and each mode shape whose frequency is at least 1e-4 from
/// its neighbours' (the next one is in the file): a repeated frequency's shapes are not unique.
fn run_modal(case: &str, model: &Model, expected: &Value) -> Result<(), String> {
    let settings: ModalSettings = serde_json::from_value(serde_json::json!({
        "modes": expected["modal"]["modes"], "mass_combo": expected["modal"]["mass_combo"],
        "mass_direction": expected["modal"]["mass_direction"], "gravity": expected["modal"]["gravity"],
        "hold_loose_rotations": false
    }))
    .map_err(|e| format!("{case}: modal settings: {e}"))?;
    let got = modes(model, &settings).map_err(|e| format!("{case}: modes: {e}"))?;
    let want_f: Vec<f64> = expected["frequencies"].as_array().ok_or("no frequencies")?.iter().filter_map(Value::as_f64).collect();
    let shapes = expected["shapes"].as_array().ok_or("no shapes")?;
    let mut scale = BTreeMap::new();
    scale.insert("frequency".to_string(), want_f.iter().fold(0.0_f64, |a, x| a.max(x.abs())));
    for (q, range) in [("translation", 0..3), ("rotation", 3..6)] {
        let big = shapes
            .iter()
            .flat_map(|s| s.as_object().into_iter().flat_map(|o| o.values()))
            .flat_map(|v| v.as_array().into_iter().flatten().skip(range.start).take(3))
            .filter_map(Value::as_f64)
            .fold(0.0_f64, |a, x| a.max(x.abs()));
        scale.insert(format!("shape.{q}"), big);
    }
    let ck = Check { case: case.to_string(), combo: "modal".into(), scale };
    ck.list("frequencies", "frequency", &got.frequencies, &expected["frequencies"])?;
    let next = expected["next_frequency"].as_f64().ok_or("no next_frequency")?;
    for (k, want) in shapes.iter().enumerate() {
        let f = want_f.get(k).copied().unwrap_or(0.0);
        let neighbours = [k.checked_sub(1).and_then(|i| want_f.get(i).copied()), Some(want_f.get(k + 1).copied().unwrap_or(next))];
        if neighbours.into_iter().flatten().any(|g| (g - f).abs() < 1e-4 * f) {
            continue;
        }
        let shape = got.shapes.get(k).ok_or("too few shapes")?;
        for (node, wv) in want.as_object().ok_or("shape not an object")? {
            let g = shape.get(node).ok_or(format!("{case}: mode {} has no node {node}", k + 1))?;
            let wv = wv.as_array().ok_or("node values not a list")?;
            for (d, (a, b)) in g.iter().zip(wv).enumerate() {
                let qty = if d < 3 { "shape.translation" } else { "shape.rotation" };
                ck.num(&format!("mode {} node {node}[{d}]", k + 1), qty, *a, b.as_f64().ok_or("not a number")?)?;
            }
        }
    }
    Ok(())
}

#[test]
fn cases_match_pynite() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/oracle");
    let mut dirs: Vec<_> = std::fs::read_dir(&root).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect();
    dirs.sort();
    assert!(!dirs.is_empty(), "no oracle cases in {}", root.display());
    let errors: Vec<String> = dirs.iter().filter_map(|d| run_case(d).err()).collect();
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}

/// Cases kept outside the repo (claude_fusion's cross-check writes them): every folder under
/// `SOLIDCRAFT_ORACLE_DIR`, one line each. A folder holding `export-mismatch.txt` is skipped: its
/// model.json did not reproduce the PyNite solve it came from. Nothing to do when the variable is unset.
#[test]
fn extra_cases_match_pynite() {
    let Some(root) = std::env::var_os("SOLIDCRAFT_ORACLE_DIR") else { return };
    let mut dirs: Vec<_> = std::fs::read_dir(&root).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect();
    dirs.sort();
    let (mut failed, mut skipped) = (0, 0);
    let report = std::env::var_os("SOLIDCRAFT_ORACLE_REPORT");
    let mut lines = Vec::new();
    for d in &dirs {
        let name = d.file_name().and_then(|s| s.to_str()).unwrap_or("?");
        if d.join("export-mismatch.txt").exists() {
            skipped += 1;
            println!("skipped  {name}: export-mismatch.txt");
            continue;
        }
        WORST.with(|w| *w.borrow_mut() = Worst::default());
        let outcome = run_case(d);
        let w = WORST.with(|w| w.borrow().clone());
        match &outcome {
            Ok(()) => println!("match    {name}  worst {:.2e} ({} numbers; {})", w.rel, w.count, w.at),
            Err(e) => {
                failed += 1;
                println!("MISMATCH {e}");
            }
        }
        lines.push(serde_json::json!({
            "case": name, "ok": outcome.is_ok(), "worst": w.rel, "at": w.at, "compared": w.count,
            "error": outcome.err(),
        }));
    }
    if let Some(path) = report {
        let text: String = lines
            .iter()
            .map(|l| {
                format!(
                    "{l}
"
                )
            })
            .collect();
        std::fs::write(&path, text).unwrap();
    }
    println!("{} cases: {} match, {failed} mismatch, {skipped} skipped", dirs.len(), dirs.len() - failed - skipped);
    assert_eq!(failed, 0, "{failed} of {} cases do not match PyNite (run with --nocapture for the list)", dirs.len());
}
