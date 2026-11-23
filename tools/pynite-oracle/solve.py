"""Run PyNite 3.2.1 on a solidcraft-structure `Model` JSON and print the reference numbers.

    python -I solve.py model.json [--p-delta] > expected.json

With --p-delta it runs `analyze_PDelta` and marks the file `"analysis": "P-Delta"`.
With --modal MODES COMBO DIRECTION GRAVITY (DIRECTION X, Y or Z) it runs `analyze_modal` and writes
`"analysis": "Modal"`, the settings, the frequencies, the next frequency (so the test can tell repeated
modes, whose shapes are not unique) and the mode shapes, signed as the port signs them.

Refuses (exit 2, message on stderr) any model PyNite cannot represent.
"""
import contextlib
import io
import json
import math
import sys

from Pynite import FEModel3D

DOFS = ["DX", "DY", "DZ", "RX", "RY", "RZ"]
FORCES = ["FX", "FY", "FZ", "MX", "MY", "MZ"]
STATIONS = 11
QUAD_POINTS = [[0.0, 0.0], [0.5, 0.5], [-0.5, 0.25]]  # (xi, eta)


def refuse(msg):
    print(f"solve.py: refused: {msg}", file=sys.stderr)
    sys.exit(2)


def build(m):
    f = FEModel3D()
    for n, v in m["nodes"].items():
        f.add_node(n, v["x"], v["y"], v["z"])
    for n, v in m["materials"].items():
        f.add_material(n, v["e"], v["g"], v["nu"], v["weight_density"], v.get("fy"))
    for n, v in m["sections"].items():
        f.add_section(n, v["a"], v["iy"], v["iz"], v["j"])
    tc = False
    for n, v in m["members"].items():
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
    translation (any component if nothing translates); among those within 1e-6 of it, the first in
    node-name order, then DX DY DZ."""
    for dofs in (range(3), range(6)):
        vals = [value(n, k) for n in names for k in dofs]
        big = max(abs(v) for v in vals)
        if big > 0:
            return next(v for v in vals if abs(v) >= big * (1 - 1e-6))
    return 0.0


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


def main():
    args = sys.argv[1:]
    p_delta = "--p-delta" in args
    args = [a for a in args if a != "--p-delta"]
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
    f, tc = build(m)
    if not m.get("combos"):
        f.add_load_combo("Combo 1", {"Case 1": 1.0})
    if modal_args:
        modes, combo, direction, gravity = int(modal_args[0]), modal_args[1], modal_args[2], float(modal_args[3])
        json.dump(modal(f, m, modes, combo, direction, gravity), sys.stdout, allow_nan=False, separators=(",", ":"))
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
    if p_delta:
        out["analysis"] = "P-Delta"
    json.dump(out, sys.stdout, allow_nan=False, separators=(",", ":"))
    print()


if __name__ == "__main__":
    main()
