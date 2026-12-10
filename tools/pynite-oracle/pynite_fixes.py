"""PyNite 3.2.1 with the corrections solidcraft-structure makes (docs/structural-solver.md, Differences
from PyNite), so the port can be compared with PyNite where stock PyNite is wrong. Nothing on disk is
changed: `apply()` replaces methods of the imported package for this process only.

- Member loads (found by this port's verification): `PhysMember.descritize` gives a sub-member that a
  linearly varying load covers from end to end the wrong end intensity, because its interpolation
  closure reads `w1` after it has been overwritten with the intensity at the sub-member's start. The
  load is sliced again here with the original intensities.
- Modal (differences 15 and 16): `Member3D.consistent_m` takes the torsional mass from (Iy + Iz)/A
  instead of J/A, and `Member3D.lumped_m` splits a load mass by the lever rule, (L - x)/L and x/L
  (PyNite's (1 - x)/L is right only for L = 1), with x kept on the member.
- Pushover (differences 19 to 26): `pushover()` below replaces `FEModel3D.analyze_pushover`. It keeps
  PyNite's method and its element matrices (`ke`, `kg`, `T`, `fer`, `f`, the preload solvers and the
  result functions) and corrects the signed yield-surface gradient, the unloading check, the step
  fraction search, the plastic band, the P-Delta axial force, enforced displacements in the steps, and
  stops at a mechanism with its load factor. As in the port, no plastic end may drift beyond Phi = 1.01:
  a step that would take one there is cut back, and when less than a millionth of a step fits, the push
  ends as a mechanism; so does a step whose displacement per unit push is over 10 000 times the first
  step's.

Adapted from PyNite 3.2.1 (MIT, Copyright (c) 2018 D. Craig Brinck), `Member3D.py`, `Analysis.py` and
`FEModel3D.py`; see the notice in crates/structure/src/lib.rs.
"""
import numpy as np

from Pynite import Analysis
from Pynite.Member3D import Member3D
from Pynite.PhysMember import PhysMember

ON_SURFACE = 1e-8
TAU_ACCEPT = 0.9995
FULL_STEP = 0.99995
DRIFT = 1e-2
MIN_RATIO = 1e-6
FLEX_LIMIT = 1e4

_original_consistent_m = Member3D.consistent_m


def _consistent_m(self, mass_combo_name, gravity=1.0):
    section = self.section
    j = section.J
    section.J = section.Iy + section.Iz
    try:
        return _original_consistent_m(self, mass_combo_name, gravity)
    finally:
        section.J = j


def _lumped_m(self, load_mass, x):
    L = self.L()
    x = min(max(x, 0.0), L)
    m = np.zeros((12, 12))
    mi, mj = load_mass * (L - x) / L, load_mass * x / L
    for k in (0, 1, 2):
        m[k, k] = mi
        m[6 + k, 6 + k] = mj
    m[4, 4] = m[5, 5] = mi * x ** 2
    m[10, 10] = m[11, 11] = mj * (L - x) ** 2
    return m


_original_descritize = PhysMember.descritize


def _descritize(self):
    _original_descritize(self)
    xi0 = np.array([self.i_node.X, self.i_node.Y, self.i_node.Z])
    v = np.array([self.j_node.X, self.j_node.Y, self.j_node.Z]) - xi0
    L = np.linalg.norm(v)
    if L == 0:
        return
    u = v / L
    at = lambda n: float(np.dot(np.array([n.X, n.Y, n.Z]) - xi0, u))
    for sub in self.sub_members.values():
        xi, xj = at(sub.i_node), at(sub.j_node)
        sub.DistLoads = []
        for direction, w1, w2, x1_load, x2_load, case, self_weight in self.DistLoads:
            if x1_load <= xj and x2_load > xi:
                w = lambda x: (w2 - w1) / (x2_load - x1_load) * (x - x1_load) + w1
                a, wa = (x1_load - xi, w1) if x1_load > xi else (0, w(xi))
                b, wb = (x2_load - xi, w2) if x2_load < xj else (xj - xi, w(xj))
                sub.DistLoads.append([direction, wa, wb, a, b, case, self_weight])


def apply():
    Member3D.consistent_m = _consistent_m
    Member3D.lumped_m = _lumped_m
    PhysMember.descritize = _descritize


class Refused(Exception):
    pass


def _caps(sub):
    s = sub.section
    fy = s.material.fy
    return fy * s.A, fy * s.Zy, fy * s.Zz


def _phi(caps, fx, my, mz):
    p, a, b = fx / caps[0], my / caps[1], mz / caps[2]
    return p * p + b * b + a ** 4 + 3.5 * p * p * b * b + 3 * p ** 6 * a * a + 4.5 * b ** 4 * a * a


def _grad(caps, fx, my, mz):
    py, mpy, mpz = caps
    p, a, b = fx / py, my / mpy, mz / mpz
    return np.array([(2 * p + 7 * p * b * b + 18 * p ** 5 * a * a) / py,
                     (4 * a ** 3 + 6 * p ** 6 * a + 9 * b ** 4 * a) / mpy,
                     (2 * b + 7 * p * p * b + 18 * b ** 3 * a * a) / mpz])


def _ends(f, e):
    b = 6 * e
    return f[b], f[b + 4], f[b + 5]


def _plastic(caps, f, e):
    return _phi(caps, *_ends(f, e)) >= 1 - ON_SURFACE


def _G(caps, f):
    g = np.zeros((12, 2))
    for e in (0, 1):
        if _plastic(caps, f, e):
            d = _grad(caps, *_ends(f, e))
            g[6 * e, e], g[6 * e + 4, e], g[6 * e + 5, e] = d
    return g


def _tau(caps, f, df):
    tau = 1.0
    for e in (0, 1):
        (fx, my, mz), (dx, dy, dz) = _ends(f, e), _ends(df, e)
        phi = lambda s: _phi(caps, fx + s * dx, my + s * dy, mz + s * dz)
        if phi(0.0) < 1 - ON_SURFACE and phi(1.0) > 1:
            lo, hi = 0.0, 1.0
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                if mid <= lo or mid >= hi:
                    break
                lo, hi = (lo, mid) if phi(mid) >= 1 else (mid, hi)
            tau = min(tau, hi)
    return tau


def _has_zero_pivot(K):
    """The skyline's test (crates/structure/src/skyline.rs): a pivot at most 1e-10 of its own
    original diagonal, or a diagonal at most 1e-14 of the largest one."""
    A = np.array(K, dtype=float)
    n = len(A)
    diag = np.diag(K).copy()
    top = np.max(np.abs(diag)) if n else 0.0
    for j in range(n):
        d = A[j, j]
        if d <= 1e-10 * diag[j] or diag[j] <= 1e-14 * top:
            return True
        A[j + 1:, j + 1:] -= np.outer(A[j + 1:, j], A[j, j + 1:]) / d
    return False


def _dofs(sub):
    return [sub.i_node.ID * 6 + k for k in range(6)] + [sub.j_node.ID * 6 + k for k in range(6)]


def pushover(model, push_combo, steps, p_delta=False, max_retries=30, control=None):
    """The corrected pushover. Returns {primary: {"status", "load_factor", "curve", "hinges"}} and leaves
    each primary combination's final state in the model, so PyNite's result functions report it."""
    Analysis._prepare_model(model)
    D1, D2i, D2 = Analysis._partition_D(model)
    n = len(model.nodes) * 6
    push = model.load_combos[push_combo]
    primaries = [c for c in model.load_combos.values() if c.name != push_combo]
    subs = [(pm, s) for pm in model.members.values() for s in pm.sub_members.values()]
    out = {}
    for combo in primaries:
        combo.combo_tags = ['primary']
    for combo in primaries:
        name = combo.name
        FER1, _ = Analysis._partition(model, model.FER(name), D1, D2i)
        P1, _ = Analysis._partition(model, model.P(name), D1, D2i)
        if p_delta:
            Analysis._PDelta(model, name, P1, FER1, D1, D2i, D2, False, False, False, 30)
        else:
            Analysis._first_order(model, name, P1, FER1, D1, D2i, D2, False, False, False, 30)
        D = np.array(model._D[name], dtype=float).reshape(n)
        f = {s.name: np.array(s.f(name), dtype=float).reshape(12) for _, s in subs}
        caps = {s.name: _caps(s) for _, s in subs}
        for pm, s in subs:
            for e in (0, 1):
                if _phi(caps[s.name], *_ends(f[s.name], e)) > 1 + ON_SURFACE:
                    raise Refused(f"the primary loads alone pass the yield surface of member {pm.name}")
        reversed_ = {s.name: [False, False] for _, s in subs}
        plastic = {s.name: [_plastic(caps[s.name], f[s.name], e) for e in (0, 1)] for _, s in subs}
        fer_push = {s.name: np.array(s.fer(push_combo), dtype=float).reshape(12) for _, s in subs}
        P_push = np.array(model.P(push_combo), dtype=float).reshape(n)
        FER_push = np.array(model.FER(push_combo), dtype=float).reshape(n)
        # Everything but the members (springs, quads, plates, support springs) stays elastic.
        K_other = np.array(model.Ke(name, False, False, False), dtype=float)
        for _, s in subs:
            idx = _dofs(s)
            K_other[np.ix_(idx, idx)] -= np.array(s.Ke(), dtype=float)
        inc = 1.0 / steps
        node_ids = {nd.name: nd.ID for nd in model.nodes.values()}
        ctl = (lambda: float(D[node_ids[control[0]] * 6 + control[1]])) if control else (lambda: None)
        flex0 = [0.0]
        res = {"status": "Completed", "load_factor": 0.0, "curve": [], "hinges": [], "phi": [], "lf": []}

        def worst_phi():
            return max((_phi(caps[s.name], *_ends(f[s.name], e)) for _, s in subs for e in (0, 1)), default=0.0)

        def trial(frac):
            ratio = 1.0
            for _ in range(max_retries):
                K = K_other.copy()
                parts = {}
                for _, s in subs:
                    T = np.array(s.T(), dtype=float)
                    fs = f[s.name]
                    keg = np.array(s.ke(), dtype=float)
                    if p_delta:
                        keg = keg + np.array(s.kg((fs[6] - fs[0]) / 2), dtype=float)
                    G = _G(caps[s.name], fs)
                    Gk = G.copy()
                    for e in (0, 1):
                        if reversed_[s.name][e]:
                            Gk[:, e] = 0
                    kt = keg - keg @ Gk @ np.linalg.pinv(Gk.T @ keg @ Gk) @ Gk.T @ keg
                    idx = _dofs(s)
                    K[np.ix_(idx, idx)] += T.T @ kt @ T
                    parts[s.name] = (T, keg, G, kt, idx)
                K11 = K[np.ix_(D1, D1)]
                if _has_zero_pivot(K11):
                    return None
                scale = ratio * frac
                dD = np.zeros(n)
                dD[D1] = np.linalg.solve(K11, scale * (P_push[D1] - FER_push[D1]))
                flex = np.max(np.abs(dD)) / max(scale, 1e-308)
                if flex0[0] == 0.0:
                    flex0[0] = flex
                elif flex > FLEX_LIMIT * flex0[0]:
                    return None
                rerun, tau, drift, dfs = False, 1.0, 1.0, {}
                for _, s in subs:
                    T, keg, G, kt, idx = parts[s.name]
                    dd = T @ dD[idx]
                    lam = np.linalg.pinv(G.T @ keg @ G) @ G.T @ keg @ dd
                    for e in (0, 1):
                        unloading = _plastic(caps[s.name], f[s.name], e) and lam[e] < 0
                        if unloading != reversed_[s.name][e]:
                            reversed_[s.name][e] = unloading
                            rerun = True
                    df = kt @ dd + scale * fer_push[s.name]
                    tau = min(tau, _tau(caps[s.name], f[s.name], df))
                    for e in (0, 1):
                        if _plastic(caps[s.name], f[s.name], e):
                            before = _phi(caps[s.name], *_ends(f[s.name], e))
                            after = _phi(caps[s.name], *_ends(f[s.name] + df, e))
                            if after > 1 + DRIFT:
                                room = max(1 + DRIFT - before, 0.0)
                                drift = min(drift, 0.9 * (room / max(after - before, 1e-308)) ** 0.5)
                    dfs[s.name] = df
                if tau < TAU_ACCEPT:
                    ratio *= tau
                    rerun = True
                elif drift < 1.0:
                    ratio *= drift
                    if ratio < MIN_RATIO:
                        return None
                    rerun = True
                if not rerun:
                    D[:] = D + dD
                    for k, df in dfs.items():
                        f[k] = f[k] + df
                    return ratio
            raise Refused(f"a load step did not settle after {max_retries} retries")

        res["curve"].append(ctl())
        res["phi"].append(worst_phi())
        res["lf"].append(0.0)
        for step in range(1, steps + 1):
            done, stop = 0.0, False
            while done < FULL_STEP:
                r = trial((1 - done) * inc)
                if r is None:
                    res["status"] = "Mechanism"
                    res["curve"].append(ctl())
                    res["phi"].append(worst_phi())
                    res["lf"].append(res["load_factor"])
                    stop = True
                    break
                done += (1 - done) * r
                res["load_factor"] = (step - 1 + done) * inc
                for pm, s in subs:
                    for e in (0, 1):
                        now = _plastic(caps[s.name], f[s.name], e)
                        if now and not plastic[s.name][e]:
                            node = s.i_node if e == 0 else s.j_node
                            x = float(np.linalg.norm([node.X - pm.i_node.X, node.Y - pm.i_node.Y, node.Z - pm.i_node.Z]))
                            if not any(h["member"] == pm.name and abs(h["x"] - x) <= 1e-9 * (1 + abs(x)) for h in res["hinges"]):
                                res["hinges"].append({"member": pm.name, "x": x, "step": step, "load_factor": res["load_factor"]})
                        plastic[s.name][e] = now
            if stop:
                break
            res["load_factor"] = step * inc
            res["curve"].append(ctl())
            res["phi"].append(worst_phi())
            res["lf"].append(res["load_factor"])
            c = ctl()
            if control and abs(c) >= abs(control[2]):
                res["status"] = "ControlLimit"
                break
        # The final state, for PyNite's result functions: the primary loads plus the push reached.
        model._D[name] = D.reshape(n, 1)
        for nd in model.nodes.values():
            for k, attr in enumerate(("DX", "DY", "DZ", "RX", "RY", "RZ")):
                getattr(nd, attr)[name] = float(D[nd.ID * 6 + k])
        for _, s in subs:
            s.f_nonlin[name] = f[s.name].copy()
        lf = res["load_factor"]
        total = dict(combo.factors)
        for case, factor in push.factors.items():
            total[case] = total.get(case, 0.0) + lf * factor
        combo.factors = total
        out[name] = res
    model.solution = 'Pushover'
    model._pushover_P_Delta = p_delta
    model._pushover_state = {c.name: {"push_combo": push_combo, "step_num": 0} for c in primaries}
    Analysis._calc_reactions(model, False, combo_tags=['primary'])
    return out
