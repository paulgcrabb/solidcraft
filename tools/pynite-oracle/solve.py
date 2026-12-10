"""Run PyNite 3.2.1 on a solidcraft-structure `Model` JSON and print the reference numbers.

    python -I solve.py model.json [--p-delta] [--pushover PUSH_COMBO STEPS [NODE DOF]] > expected.json

With --p-delta it runs `analyze_PDelta` and marks the file `"analysis": "P-Delta"`.
With --pushover it runs `analyze_pushover`, pushing PUSH_COMBO (its first factor must be 1) in STEPS
equal steps onto every other combination, and writes `"analysis": "Pushover"`, the settings, and per
primary combination the final state and, with NODE DOF (0..5), that displacement after every step.
It refuses a push PyNite cannot finish (PyNite raises at a mechanism, and on many hinge sign cases).
With --fixed it applies `pynite_fixes` first (PyNite with the port's corrections: modal mass, and a
corrected pushover that also writes the status and the hinges) and marks the file `"fixed": true`.
With --modal MODES COMBO DIRECTION GRAVITY (DIRECTION X, Y or Z) it runs `analyze_modal` and writes
`"analysis": "Modal"`, the settings, the frequencies, the next frequency (so the test can tell repeated
modes, whose shapes are not unique) and the mode shapes, signed as the port signs them.

Refuses (exit 2, message on stderr) any model PyNite cannot represent.
"""
import contextlib
import io
import json
import math
import os
import sys

# `python -I` leaves this folder off the path; pynite_fixes lives next to this file.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from Pynite import FEModel3D

DOFS = ["DX", "DY", "DZ", "RX", "RY", "RZ"]
FORCES = ["FX", "FY", "FZ", "MX", "MY", "MZ"]
STATIONS = 11
QUAD_POINTS = [[0.0, 0.0], [0.5, 0.5], [-0.5, 0.25]]  # (xi, eta)


def refuse(msg):
    print(f"solve.py: refused: {msg}", file=sys.stderr)
    sys.exit(2)


def build(m, steel=False):
    f = FEModel3D()
    for n, v in m["nodes"].items():
        f.add_node(n, v["x"], v["y"], v["z"])
    for n, v in m["materials"].items():
        f.add_material(n, v["e"], v["g"], v["nu"], v["weight_density"], v.get("fy"))
    for n, v in m["sections"].items():
        f.add_section(n, v["a"], v["iy"], v["iz"], v["j"])
    tc = False
    for n, v in m["members"].items():
        if steel:
            # A steel section carries its material: one per (section, material) pair.
            s = m["sections"][v["section"]]
            name = f"{v['section']}@{v['material']}"
            if name not in f.sections:
                f.add_steel_section(name, s["a"], s["iy"], s["iz"], s["j"], s["zy"], s["zz"], v["material"])
            v = dict(v, section=name)
        if v.get("local_y") is not None:
            refuse(f"member {n}: local_y")
        if any(v.get("offset_i", [0, 0, 0])) or any(v.get("offset_j", [0, 0, 0])):
            refuse(f"member {n}: offsets")
        kind = v.get("kind", "Both")
        tc |= kind != "Both"
        f.add_member(n, v["i"], v["j"], v["material"], v["section"], v.get("rotation_deg", 0.0),
                     tension_only=kind == "TensionOnly", comp_only=kind == "CompressionOnly")
        r = v.get("releases")
        if r and any(r):
            f.def_releases(n, *r)
    for n, v in m.get("springs", {}).items():
        kind = v.get("kind", "Both")
        tc |= kind != "Both"
        f.add_spring(n, v["i"], v["j"], v["k"], tension_only=kind == "TensionOnly", comp_only=kind == "CompressionOnly")
    for kind, add in (("quads", f.add_quad), ("plates", f.add_plate)):
        for n, v in m.get(kind, {}).items():
            if kind == "plates" and (v.get("kx_mod", 1.0) != 1.0 or v.get("ky_mod", 1.0) != 1.0):
                refuse(f"plate {n}: kx_mod/ky_mod")
            add(n, v["i"], v["j"], v["m"], v["n"], v["t"], v["material"], v.get("kx_mod", 1.0), v.get("ky_mod", 1.0))
    for n, s in m.get("supports", {}).items():
        f.def_support(n, *s)
    for s in m.get("support_springs", []):
        d = {"Both": None, "Plus": "+", "Minus": "-"}[s.get("direction", "Both")]
        tc |= d is not None
        f.def_support_spring(s["node"], DOFS[s["dof"]], s["k"], d)
    for e in m.get("enforced", []):
        f.def_node_disp(e["node"], DOFS[e["dof"]], e["value"])
    case = lambda v: v.get("case", "Case 1")
    for v in m.get("node_loads", []):
        f.add_node_load(v["node"], FORCES[v["dof"]], v["p"], case(v))
    for v in m.get("member_point_loads", []):
        f.add_member_pt_load(v["member"], v["dir"], v["p"], v["x"], case(v))
    for v in m.get("member_dist_loads", []):
        f.add_member_dist_load(v["member"], v["dir"], v["w1"], v["w2"], v.get("x1"), v.get("x2"), case(v))
    for v in m.get("self_weight", []):
        f.add_member_self_weight(v["dir"], v["factor"], case(v))
    for v in m.get("pressures", []):
        (f.add_quad_surface_pressure if v["element"] in m.get("quads", {}) else f.add_plate_surface_pressure)(
            v["element"], v["p"], case(v))
    for n, v in m.get("combos", {}).items():
        f.add_load_combo(n, v["factors"], v.get("tags") or None)
    return f, tc


def dist(a, b):
    return math.dist((a.X, a.Y, a.Z), (b.X, b.Y, b.Z))


def results(f, m, combo):
    out = {"displacements": {}, "reactions": {}, "members": {}, "quads": {}, "plates": {}}
    for n, node in f.nodes.items():
        out["displacements"][n] = [getattr(node, d)[combo] for d in DOFS]
    held = set(m.get("supports", {})) | {s["node"] for s in m.get("support_springs", [])} | {e["node"] for e in m.get("enforced", [])}
    for n in sorted(held):
        out["reactions"][n] = [getattr(f.nodes[n], "Rxn" + d)[combo] for d in FORCES]
    for n, mem in f.members.items():
        L = mem.L()
        xs = [L * k / (STATIONS - 1) for k in range(STATIONS)]
        out["members"][n] = {
            "axial": [mem.axial(x, combo) for x in xs],
            "shear_y": [mem.shear("Fy", x, combo) for x in xs],
            "shear_z": [mem.shear("Fz", x, combo) for x in xs],
            "moment_y": [mem.moment("My", x, combo) for x in xs],
            "moment_z": [mem.moment("Mz", x, combo) for x in xs],
            "torque": [mem.torque(x, combo) for x in xs],
            "defl_x": [mem.deflection("dx", x, combo) for x in xs],
            "defl_y": [mem.deflection("dy", x, combo) for x in xs],
            "defl_z": [mem.deflection("dz", x, combo) for x in xs],
        }
    flat = lambda a: [float(v) for v in a.flatten()]
    for n, q in f.quads.items():
        out["quads"][n] = {
            "points": QUAD_POINTS,
            "moment": [flat(q.moment(r, s, True, combo)) for r, s in QUAD_POINTS],
            "shear": [flat(q.shear(r, s, True, combo)) for r, s in QUAD_POINTS],
            "membrane": [flat(q.membrane(r, s, True, combo)) for r, s in QUAD_POINTS],
        }
    for n, p in f.plates.items():
        w, h = dist(p.i_node, p.j_node), dist(p.i_node, p.n_node)
        pts = [[0.5 * w, 0.5 * h], [0.25 * w, 0.75 * h]]
        # Mx, My only: Mxy differs by design (this port uses plate theory, PyNite over-reports by 1/(1-nu^2)),
        # and the shears contain Mxy terms. Global plate results crash under numpy 2, so local only.
        out["plates"][n] = {
            "points": pts,
            "moment": [flat(p.moment(x, y, True, combo))[:2] for x, y in pts],
            "membrane": [flat(p.membrane(x, y, True, combo)) for x, y in pts],
        }
    return out


def round10(v):
    # 10 significant digits keep the fixtures small; the test tolerance is 1e-6 relative.
    if isinstance(v, float):
        return float(f"{v:.10g}")
    if isinstance(v, list):
        return [round10(x) for x in v]
    if isinstance(v, dict):
        return {k: round10(x) for k, x in v.items()}
    return v


def sign_lead(names, value):
    """The component fixing a mode's sign, as the port picks it (modal.rs `sign_lead`): the largest
    translation, or the largest rotation when every translation is at most 1e-9 of the shape's
    largest component (a pure torsional mode's round-off); among those within 1e-6 of it, the first in
    node-name order, then by degree of freedom."""
    big = lambda dofs: max((abs(value(n, k)) for n in names for k in dofs), default=0.0)
    dofs = range(3) if big(range(3)) > 1e-9 * big(range(6)) else range(3, 6)
    top = big(dofs)
    return next((value(n, k) for n in names for k in dofs if top > 0 and abs(value(n, k)) >= top * (1 - 1e-6)), 0.0)


def modal(f, m, modes, combo, direction, gravity):
    with contextlib.redirect_stdout(io.StringIO()):
        f.analyze_modal(num_modes=modes + 1, mass_combo_name=combo, mass_direction=direction, gravity=gravity)
    names = sorted(f.nodes)
    # PyNite writes an enforced displacement's value into every mode shape; a mode does not move a DOF
    # held at a set value, so those are 0 here, as in the port.
    held = {(e["node"], e["dof"]) for e in m.get("enforced", [])}
    shapes = []
    for i in range(modes):
        value = lambda n, k: 0.0 if (n, k) in held else float(getattr(f.nodes[n], DOFS[k])[f"Mode {i + 1}"])
        sign = -1.0 if sign_lead(names, value) < 0 else 1.0
        shapes.append({n: [sign * value(n, k) for k in range(6)] for n in names})
    freqs = [float(x) for x in f.frequencies]
    return {"source": "PyNite 3.2.1", "analysis": "Modal",
            "modal": {"modes": modes, "mass_combo": combo, "mass_direction": "F" + direction, "gravity": gravity},
            "frequencies": round10(freqs[:modes]), "next_frequency": round10(freqs[modes]), "shapes": round10(shapes)}


def pushover_fixed(f, m, push, steps, trace, p_delta):
    import pynite_fixes
    control = (trace[0], trace[1], float("inf")) if trace else None
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            res = pynite_fixes.pushover(f, push, steps, p_delta=p_delta, control=control)
    except pynite_fixes.Refused as e:
        refuse(f"corrected pushover: {e}")
    primaries = [c for c in f.load_combos if c != push]
    out = {"source": "PyNite 3.2.1", "fixed": True, "analysis": "Pushover",
           "pushover": {"push_combo": push, "steps": steps, "p_delta": p_delta,
                        "control": {"node": trace[0], "dof": trace[1]} if trace else None},
           "combos": round10({c: results(f, m, c) for c in primaries}),
           "load_factor": {c: res[c]["load_factor"] for c in primaries},
           "status": {c: res[c]["status"] for c in primaries},
           "hinges": {c: [round10(h) for h in res[c]["hinges"]] for c in primaries},
           # Not compared: the largest Phi over all piece ends and the load factor after every step.
           "phi": {c: round10(res[c]["phi"]) for c in primaries},
           "lf": {c: round10(res[c]["lf"]) for c in primaries}}
    if trace:
        # The port's curve has no point for the primary loads alone (it is compared from step 1).
        out["curve"] = round10({c: res[c]["curve"][1:] for c in primaries})
    return out


def pushover(f, m, push, steps, trace, p_delta):
    combo = m["combos"][push]
    first = next(iter(combo["factors"].values()), None)
    if first != 1.0:
        refuse("the push combination's first factor must be 1")
    # PyNite pushes the push combination's own factors per step, until its first factor sums to 1.
    f.load_combos[push].factors = {c: v / steps for c, v in combo["factors"].items()}
    node, dof = trace if trace else (None, None)
    traces = {"control": lambda c: float(getattr(f.nodes[node], DOFS[dof])[c])} if trace else None
    chatter = io.StringIO()
    try:
        with contextlib.redirect_stdout(chatter):
            f.analyze_pushover(check_stability=False, push_combo=push, max_iter=30, sparse=False, traces=traces, P_Delta=p_delta)
    except Exception as e:
        refuse(f"PyNite's pushover stopped: {type(e).__name__}: {e}")
    primaries = [c for c in f.load_combos if c != push]
    out = {"source": "PyNite 3.2.1", "analysis": "Pushover",
           "pushover": {"push_combo": push, "steps": steps, "p_delta": p_delta,
                        "control": {"node": node, "dof": dof} if trace else None},
           "combos": round10({c: results(f, m, c) for c in primaries}),
           "load_factor": {c: f._pushover_state[c]["load_factor"] for c in primaries}}
    if trace:
        out["curve"] = round10({c: f._pushover_traces[c]["control"] for c in primaries})
    return out


def main():
    args = sys.argv[1:]
    p_delta = "--p-delta" in args
    fixed = "--fixed" in args
    args = [a for a in args if a not in ("--p-delta", "--fixed")]
    if fixed:
        import pynite_fixes
        pynite_fixes.apply()
    push_args = None
    if "--pushover" in args:
        k = args.index("--pushover")
        rest = args[k + 1:k + 5]
        n = next((i for i, a in enumerate(rest) if a.startswith("--")), len(rest))
        if n not in (2, 4):
            sys.exit(__doc__)
        push_args = rest[:n]
        args = args[:k] + args[k + 1 + n:]
    modal_args = None
    if "--modal" in args:
        k = args.index("--modal")
        modal_args = args[k + 1:k + 5]
        args = args[:k] + args[k + 5:]
        if len(modal_args) != 4 or modal_args[2] not in ("X", "Y", "Z"):
            sys.exit(__doc__)
    if len(args) != 1:
        sys.exit(__doc__)
    with open(args[0]) as fh:
        m = json.load(fh)
    f, tc = build(m, steel=push_args is not None)
    if push_args:
        trace = (push_args[2], int(push_args[3])) if len(push_args) == 4 else None
        out = (pushover_fixed if fixed else pushover)(f, m, push_args[0], int(push_args[1]), trace, p_delta)
        json.dump(out, sys.stdout, allow_nan=False, separators=(",", ":"))
        print()
        return
    if not m.get("combos"):
        f.add_load_combo("Combo 1", {"Case 1": 1.0})
    if modal_args:
        modes, combo, direction, gravity = int(modal_args[0]), modal_args[1], modal_args[2], float(modal_args[3])
        out = modal(f, m, modes, combo, direction, gravity)
        if fixed:
            out["fixed"] = True
        json.dump(out, sys.stdout, allow_nan=False, separators=(",", ":"))
        print()
        return
    chatter = io.StringIO()
    try:
        with contextlib.redirect_stdout(chatter):
            (f.analyze_PDelta if p_delta else f.analyze if tc else f.analyze_linear)()
    except Exception:
        sys.stderr.write(chatter.getvalue())
        raise
    combos = {c: results(f, m, c) for c in f.load_combos}
    out = {"source": "PyNite 3.2.1", "combos": round10(combos)}
    if fixed:
        out["fixed"] = True
    if p_delta:
        out["analysis"] = "P-Delta"
    json.dump(out, sys.stdout, allow_nan=False, separators=(",", ":"))
    print()


if __name__ == "__main__":
    main()
