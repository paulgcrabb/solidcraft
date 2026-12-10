# Structural solver

The crate `crates/structure` (package `solidcraft-structure`) solves a linear-elastic structure,
optionally with second-order (P-Delta) effects in its members, by the direct stiffness method: 3D frames of beam members, springs, supports, and quad and
rectangular-plate shells, under node, member, self-weight and pressure loads, for any number of
load combinations. It is a Rust port of [PyNite](https://github.com/JWock82/PyNite) 3.2.1.

From Rust you call `analyze(&model, &settings)` and read the results (see Using the crate).
Scripts, the CLI, the control channel and MCP use the command `simulation.structure.solve`, which
takes the same model as JSON (see The command); `simulation.structure.modes` finds natural
frequencies and `simulation.structure.pushover` runs a pushover analysis. There is no panel or results display yet.

## What it solves

- Members: 12-degree-of-freedom Euler-Bernoulli beams with end releases, rigid end offsets,
  tension-only and compression-only behaviour (iterated until the active set settles).
- Springs between two nodes, and support springs on one degree of freedom, optionally one-way
  (`Plus` or `Minus`).
- Supports (any of the six degrees of freedom held) and enforced displacements.
- Quads (four-node DKMQ bending, plane-stress membrane) and rectangular plates (12-term
  polynomial bending, plane-stress membrane).
- Point and distributed member loads, node loads, self-weight, surface pressure, and load
  combinations of named load cases.
- P-Delta (`Settings::p_delta`, the command's `p_delta`), as PyNite's `analyze_PDelta`: each
  combination is solved once with the elastic stiffness, then once more with every member piece's
  geometric stiffness for its axial force from that solve (compression softens, tension stiffens).
  Moments, slopes and deflections along a member then include P-little-delta. It is one update, not
  iterated to convergence; inside a tension/compression-only iteration both solves repeat. Springs,
  quads and plates get no geometric stiffness. Split a slender member with intermediate nodes: one
  piece per member reads the buckling load about 20% high (pinned ends), two pieces within 1%.

## P-Delta and buckling

With `p_delta`, a combination whose compression reaches a buckling load of the frame fails with
"the compressive load reaches a buckling load of the frame" (`StructError::Buckled`): the stiffness
is then no longer positive definite and the answer means nothing. This includes buckling in a
direction nothing loads, such as a column's weak axis under an in-plane load, and torsional
buckling. The check sees the buckling loads of the model as built, with its pieces' geometric
stiffness; it is not a buckling analysis, and real members buckle earlier through imperfections
and residual stresses.

A P-Delta answer is in equilibrium in the deformed shape, not about the undeformed one, so its
statics residual is not round-off, and `statics_is_error` (the command's `check_statics`) is refused
with `p_delta`.

## Natural frequencies (modal analysis)

`modes(&model, &ModalSettings)` (the command `simulation.structure.modes`) finds the lowest natural
frequencies and their mode shapes, as PyNite's `analyze_modal`.

- Mass comes from one load combination, `mass_combo`. Each self-weight entry in it gives the members
  their consistent mass: the combination's factor × weight density × length × area / `gravity`, as in
  PyNite (the entry's own factor and direction don't count). Node loads and member loads in that
  combination along `mass_direction` give lumped mass, |F| / `gravity`: at the node, on its three
  translations, or split to a member piece's ends by the lever rule from the loads' centroid, with
  PyNite's rotary inertia (mass × distance²) on the end rotations. Springs, quads and plates add
  stiffness but no mass. A degree of freedom with no mass gets a tiny one (1e-6 of the smallest) so
  the problem can be solved; a model with no mass at all is refused.
- With N and mm, `gravity` 9806.65 mm/s² makes the mass tonnes and the frequencies Hz.
- Shapes are given per node (DX DY DZ RX RY RZ), scaled so the modal mass φᵀMφ is 1 and signed so
  the largest translation is positive (the first in node-name order among those within 1e-6 of the
  largest, so a symmetric frame's mirror images are settled the same way every time). Supported and
  enforced degrees of freedom are 0. Two modes with the same frequency have no unique shapes.
- Tension- and compression-only members and one-way springs count as active.
- The solver is subspace iteration (Bathe) on the factored stiffness, `max(2p, p + 8)` vectors kept
  M-orthonormal, until every wanted mode's residual |λ K⁻¹Mφ - φ| (M-norm, φ M-normalised) is below
  1e-10, at most 500 passes. The test is on the shape, not on how much the eigenvalue still changes: a
  higher mode's eigenvalue settles long before its shape does. A Sturm-sequence check then counts the eigenvalues below the highest one reported (the
  negative pivots of K - σM) and refuses the result if one was skipped. Modes beyond the masses the
  model has (carried only by the tiny stabilising mass, at very high frequencies) mean nothing; asking
  for them is refused when the iteration cannot separate them, and otherwise they are returned, as
  PyNite returns them.
- Lumped masses make the higher modes less accurate than consistent (self-weight) mass; split a
  member into several pieces when its own vibration matters.

## Pushover (plastic hinges)

`pushover(&model, &PushoverSettings)` (the command `simulation.structure.pushover`) pushes one
combination, `push_combo`, onto each of the others in `steps` equal steps, from 0 to 1 times its
loads, as PyNite's `analyze_pushover`. It is the elastic-plastic hinge method of McGuire, Gallagher
and Ziemian, *Matrix Structural Analysis* (2nd edition), chapters 10 and 12.

- Each primary combination (every combination but the push, or those `combo_tags` select) is solved
  first, elastically (P-Delta with `p_delta`). It may have no factors at all: the push then starts
  from the unloaded structure. A primary state already past the yield surface is that
  combination's error.
- Plastic hinges form only at member piece ends (members are split at every node on them, so add
  nodes where a hinge may form along a member). An end yields when its axial force and two bending
  moments reach Orbison's yield surface, eq. 10.18 of that book:
  Φ = p² + m_z² + m_y⁴ + 3.5 p² m_z² + 3 p⁶ m_y² + 4.5 m_z⁴ m_y² = 1, with p = N / (fy A),
  m_y = M_y / (fy Z_y), m_z = M_z / (fy Z_z). In pure bending that is the plastic moment fy Z, and in
  pure axial force the squash load fy A. **The surface was fitted to wide-flange I-sections bent
  about their strong axis (local z)**; for tubes and other sections it is only an approximation.
  Torsion and shear do not enter it.
- Every member's material needs `fy` and its section the plastic moduli `zy` and `zz`. Quads, plates
  and springs stay elastic. Tension- and compression-only members and springs, and one-way support
  springs, are refused ("not supported yet").
- Each step is cut back so a hinge forms exactly at its end (a step that reaches the surface at
  99.95% of it or later is taken whole), and is redone when a hinge starts or stops unloading, up to
  `max_retries` times (30 by default; then the combination fails). A plastic hinge's forces follow
  the surface's tangent plane, so they drift slightly outside it as the push goes on; more steps
  drift less. No plastic end may drift beyond Φ = 1.01 (about 0.5% over its capacity): a step that
  would take one there is cut back.
- The push stops when it is complete, when the `control` displacement (a node and a global degree
  of freedom) reaches its limit, or when the hinges make a **mechanism**: the stiffness has a zero
  pivot and takes no more load. The load factor reached then is the collapse load factor. With
  `p_delta` a stability limit of the frame stops it the same way. Hinges that carry axial force and
  moment together, or bend about both axes, often cannot all flow the way the frame moves, so their
  mechanism keeps a small stiffness (from the members' axial compatibility) instead of a zero pivot.
  The push therefore also ends as a mechanism when a step's displacement per unit push is over
  10 000 times the first step's (stiffness under 1/10 000 of the initial), or when less than a
  millionth of a step fits within the drift limit. Without these, such a push ran on to the full
  load with displacements of hundreds of metres and forces far outside the surface.
- The result per primary combination is the push (`PushCurve`: status, the final load factor, the
  load factor and control displacement after every step, and the hinges in the order they formed,
  each with its member, position, step and load factor) and the final state, a normal
  `ComboResults` whose member views include the primary loads plus the final push.

PyNite 3.2.1's pushover stops with an error on a propped cantilever or a fixed beam loaded either
way, and on its own two examples (`test_pushover.py`) it pushes past the collapse load and ends
outside the yield surface (Φ up to 1.017 on the plastic beam and 1.186 on the moment frame). This
port fixes it (see Differences from PyNite, items 19 to 25). PyNite and the port agree step for step
until the first hinge forms in those examples, which is a hinge with axial force and moment together.

## What it does not solve

Large-deflection behaviour, material nonlinearity other than pushover's plastic hinges at member
ends (no spread of plasticity, strain hardening or local buckling), buckling loads (P-Delta only
refuses a combination at or past one), dynamic response (time history, response spectra, damping;
only the natural frequencies and shapes), thermal loads, fluids,
solid (3D continuum) elements, contact, or code checks of any kind. Results are only as good as
the assumptions: linear elastic material, small deflections (second-order only through P-Delta), Euler-Bernoulli beams (no shear
deformation), DKMQ quads and 12-term plates. It reads no bodies from the design yet; you describe
the structure in the model.

## Units and signs

The crate has no units of its own: use any consistent set. SolidCraft uses newtons, millimetres,
MPa (N/mm2) and N*mm, and these docs do too; angles are in radians (`rotation_deg` in degrees).
Global axes are the design's, Z up.

- **Axial force is positive in compression** (PyNite's convention). A spring's reported force
  follows the same sign.
- Member local axes are PyNite's: x runs from node `i` to node `j`; the default local y and z follow
  from `rotation_deg` (a member along global X has local y along global Y). `local_y` sets the
  local y direction directly.
- Reactions and displacements are in global axes (DX DY DZ RX RY RZ); member results are in local
  axes.
- Quad and plate results are always in the element's local axes, with local x from `i` to `j` and
  local z = x cross (n - i). Moments and shears are per unit length; **membrane results are
  stresses (per unit area), not forces per unit length**: multiply by the thickness for a force per
  unit length.
- `weight_density` is **weight per volume** in N/mm3, not mass density. Self-weight is
  `factor * weight_density * A`, with no g. Convert from a mass density with
  `density_kg_m3 * 1e-9 * 9.80665`; steel at 7850 kg/m3 is 7.698e-5.

## The model

A JSON object (it deserialises into `solidcraft_structure::Model`; names are yours; every
reference is checked):

```
nodes          {name: {x, y, z}}
materials      {name: {e, g, nu, weight_density, fy?}}      plates and quads use E/2(1+nu), not g
sections       {name: {a, iy, iz, j, zy?, zz?}}             zy, zz: plastic moduli (pushover)
members        {name: {i, j, material, section, rotation_deg?, local_y?, releases?, kind?,
                       offset_i?, offset_j?}}                kind: Both | TensionOnly | CompressionOnly
springs        {name: {i, j, k, kind?}}
quads, plates  {name: {i, j, m, n, t, material, kx_mod?, ky_mod?}}
supports       {node: [DX, DY, DZ, RX, RY, RZ]}              booleans, true = held
support_springs [{node, dof, k, direction?}]                 direction: Both | Plus | Minus
enforced       [{node, dof, value}]
node_loads     [{node, dof, p, case?}]                       dof 0..5 = FX FY FZ MX MY MZ
member_point_loads [{member, dir, p, x, case?}]              dir: Fx..Mz local, FX..MZ global
member_dist_loads  [{member, dir, w1, w2, x1?, x2?, case?}]
self_weight    [{dir, factor, case?}]                        dir: FX | FY | FZ
pressures      [{element, p, case?}]                         along the shell's local z
combos         {name: {factors: {case: factor}, tags?}}
```

- `releases` is 12 booleans, `true` = released: the i end, then the j end, each in the member's
  local axes in the order Fx Fy Fz Mx My Mz.
- `offset_i` and `offset_j` are rigid end offsets: **global** vectors from the node to the flexible
  member's end. The member between the two offset ends is the flexible length.
- Load positions (`x`, `x1`, `x2`) and result stations are measured **along the flexible length**,
  from its start (after `offset_i`). A load outside the flexible length is refused; a result
  station outside it is clamped to the nearer end, not refused.
- `kx_mod` and `ky_mod` on a quad must be equal; the value scales only the membrane **normal**
  stiffness (not the membrane shear, not the bending). Unequal values are refused. On a
  rectangular plate any value other than 1 is refused.
- Self-weight applies to **members only**, over their flexible length; quads and plates carry none.

The default load case is `"Case 1"`. With no `combos`, the solver uses `"Combo 1"` = 1.0 x `"Case 1"`.

## Using the crate

```rust
use solidcraft_structure::{analyze, Axis, ComboOutcome, Model, Settings};

let model: Model = serde_json::from_str(json)?;           // or build the structs directly
let results = analyze(&model, &Settings::default())?;      // Err only for a bad or too large model
for (name, outcome) in &results.combos {
    match outcome {
        ComboOutcome::Solved(c) => { /* c.displacements, c.reactions, c.statics, ... */ }
        ComboOutcome::Failed(e) => { /* unstable, not converged, ...: this combination only */ }
    }
}
let beam = results.member("Combo 1", "M1")?;               // along the flexible length
let m_root = beam.moment(Axis::Z, 0.0);
let quad = results.quad("Combo 1", "Q1")?;                 // natural coordinates r, s in [-1, 1]
let [sx, sy, txy] = quad.membrane(0.0, 0.0);               // stresses, local axes
let plate = results.plate("Combo 1", "P1")?;               // plate-local x, y from node i
```

`Results` keeps a copy of the analysed model, so the views (`member`, `quad`, `plate`) read the
model that was solved even if you change yours afterwards.

`Settings`:

- `combo_tags`: solve only the combinations tagged with any of these. Tags that select no
  combination are refused (`Invalid`, "combo_tags … select no load combination").
- `statics_is_error`: report a combination whose statics residual exceeds 1e-6 as failed.
- `hold_loose_rotations`: see Differences from PyNite, item 5.
- `max_iter`: tension/compression iterations, clamped to 1..=30 (0 means 1).
- `spring_tolerance`, `member_tolerance`: finite and not negative.

Per combination, `ComboResults` gives displacements, reactions, member end forces, spring forces,
the statics check, the inactive (slack) members and springs, the iteration count, and
`missing_cases`: the cases the combination names in its factors that no load entry uses (sorted),
which is usually a misspelt case name. `Results::unused_cases` is the reverse: cases a load entry
names that no selected combination uses.

The statics check sums the applied loads and the reactions. As in PyNite, a member or pressure
load enters it as minus its fixed-end reactions, the same node forces the solve used, so it shows
an error in the solve or the reactions but cannot catch a member load lost before that point.

### Worked example: a cantilever

A 1000 mm round tube 25.4 x 1.6 (A = 119.63 mm2, I = 8508.8 mm4, J = 2I), steel (E = 210000,
G = 81000), fixed at A, with a 100 N load along -Y at B:

```json
{
  "nodes": {"A": {"x": 0, "y": 0, "z": 0}, "B": {"x": 1000, "y": 0, "z": 0}},
  "materials": {"steel": {"e": 210000, "g": 81000, "nu": 0.3, "weight_density": 7.698e-5}},
  "sections": {"tube": {"a": 119.63, "iy": 8508.8, "iz": 8508.8, "j": 17017.6}},
  "members": {"M1": {"i": "A", "j": "B", "material": "steel", "section": "tube"}},
  "supports": {"A": [true, true, true, true, true, true]},
  "node_loads": [{"node": "B", "dof": 1, "p": -100}]
}
```

```rust
let results = analyze(&model, &Settings::default())?;
let ComboOutcome::Solved(c) = &results.combos["Combo 1"] else { /* failed */ };
c.displacements["B"][1];                         // DY = -18.6548
c.displacements["B"][5];                         // RZ = -0.02798
c.reactions["A"];                                // FY = +100, MZ = +100000
results.member("Combo 1", "M1")?.moment(Axis::Z, 0.0).abs();   // 100000 at the root
```

The tip deflects PL3/3EI = 100 x 1000^3 / (3 x 210000 x 8508.8) = 18.655 mm, so `Combo 1` reports
B's DY = -18.6548 and a rotation of -0.02798 rad about Z (PL2/2EI). The reaction at A is FY = +100 N
and MZ = 100000 N*mm. The solver returns exactly these numbers.

## The command

`simulation.structure.pushover` takes `model` (with `fy` on every member's material and `zy`, `zz`
on its section), `push_combo`, `combos` (the primary combinations to push from, default every other
one), `steps` (default 100, 1 to 10 000), `max_retries` (default 30, 1 to 1000), `p_delta`, `control`
(`{node, dof, limit}`), `hold_loose_rotations` and `stations`. It returns `units`, `conventions`,
`unused_cases` and, per primary combination, `ok` (`status`: `completed`, `control_limit` or
`mechanism`; `load_factor`; `points`; `hinges`; and `state`, the final state in the same form as
`simulation.structure.solve` reports a combination) or `error`. It refuses a result of more than
1 000 000 member stations and push points together.

`simulation.structure.modes` takes the same `model`, `modes` (default 12, 1 to 200), `mass_combo`
(default "Combo 1"), `mass_direction` (`X`, `Y` or `Z`, default `Z`), `gravity` (default 9806.65)
and `hold_loose_rotations`, and returns `units`, `iterations` and `modes`: `[{frequency, shape}]`,
lowest first. It refuses a result of more than 1 000 000 mode-shape rows (modes x nodes).

`simulation.structure.solve` takes `model` (the JSON above), `combos` (names to solve, default
all), `check_statics` (sets `statics_is_error`), `hold_loose_rotations`, `p_delta`, and `stations` (default 11,
clamped to 2 to 1001, stations along each member). It returns `units`, `conventions`,
`unused_cases` and, per combination, either `ok` (displacements, reactions, member stations of
axial, shear, torque, moment and deflection, spring forces, shell forces at the centre and
corners, the statics check, iterations, `missing_cases`) or `error` (a combination that is
unstable or does not converge fails alone). A malformed model is the command's error. It is
read-only and changes nothing in the design.

The cantilever above, as a script step:

```json
{"command": "simulation.structure.solve", "params": {"model": { "...": "the model above" }, "stations": 3}}
```

`combos["Combo 1"].ok.displacements.B[1]` is -18.6548, and `members.M1.stations[0]` carries the
100000 N*mm root moment in `moment_z`.

## Limits

Nodes at most 100 000; elements (members, springs, plates and quads together) at most 200 000;
load entries at most 1 000 000; combinations at most 1 000; tension/compression iterations at
most 30. The stiffness matrix is stored as a skyline and its size is checked before it is
allocated: at most 2 GB natively, 512 MB in the browser build. Every input number must be finite.
The command also refuses a result of more than 1 000 000 member stations (members x stations x
combinations) before solving. A pushover takes at most 10 000 steps and 1000 retries a step. A model
over a limit is refused with the limit named; nothing panics.

## Differences from PyNite

1. Every singular structure is refused and its free motion named, even where PyNite would solve
   a consistent singular system.
2. A plate's twisting moment Mxy follows plate theory (G t3/12); PyNite's is 1/(1 - nu^2) higher.
   The Mxy terms of plate shears follow.
3. Stiffness modifiers `kx_mod` and `ky_mod` are refused on rectangular plates (PyNite applies
   them to moment recovery but not stiffness), and unequal `kx_mod` and `ky_mod` are refused on quads.
4. Like PyNite, quads and plates hold each node's rotation about the element normal with a weak
   drilling spring, so a folded or warped shell carries a small statics residual (about 4e-6 on a
   folded angle). `statics_is_error` turns that into an error.
5. `hold_loose_rotations` (off by default): at a node with no rotational support, where the member
   ends' moments are the only rotational stiffness and equilibrium makes them zero, the three
   rotations (or only the free directions, when they are global axes) are held and those end
   moments released, instead of the structure being reported unstable. Pin-jointed trusses and
   frames of released members then solve. The held nodes' reactions are checked afterwards.
6. Rigid end offsets (`offset_i`, `offset_j`) and `local_y` exist here and not in PyNite.
7. `weight_density` is weight per volume (see Units and signs).
8. Quad results are local only. PyNite's `local=False` quad results apply the inverse rotation
   and keep only xx, yy and xy (and its global shear is no transformation at all), so they are
   wrong for a quad not aligned with the global axes; this port leaves them out.
9. A quad whose Jacobian is not positive at a Gauss point (a bow-tie, folded or badly distorted
   quad) is refused; PyNite only warns.
10. Two nodes at the same point inside a member (both splitting it there) are refused.
11. Outcomes are per combination: a combination that does not converge, or is unstable, fails
    alone with its reason in `Results::combos`, and the others still solve; PyNite raises an
    exception for the whole analysis.
12. A degree of freedom with an enforced displacement that also has a support spring reports the
    total ground reaction there; PyNite subtracts the spring's k·D.
13. P-Delta at or past a buckling load is refused (see P-Delta and buckling); PyNite returns
    numbers. For example, PyNite's AISC benchmark columns are past their weak-axis buckling load
    in 3D, so this port's copies of those tests hold the out-of-plane directions, as the planar
    benchmarks assume.
14. A P-Delta piece's axial force is the elastic force at its j end; PyNite takes EA/L (d_j - d_i).
    They are the same unless the piece's axial end is released (PyNite then reports a force the
    piece cannot carry). As in PyNite, the solve uses the axial forces of the first solve and the
    reported member forces those of the second.
15. Modal: the torsional mass uses the polar radius of gyration (Iy + Iz)/A; PyNite uses J/A, far
    too small for an open section such as an angle or a channel, whose torsional frequencies it then
    reports too high.
16. Modal: a member load's lumped mass goes (L - x)/L to the i end and x/L to the j end. PyNite's
    `Member3D.lumped_m` gives the i end `(1 - x)/L`, right only for L = 1: with millimetre members it
    makes masses negative and frequencies NaN. The load centroid is also kept on the piece.
17. Modal: PyNite's mode shapes carry an enforced displacement's value at that degree of freedom;
    here it is 0 (a mode does not move a degree of freedom held at a set value).
18. Modal: subspace iteration with a Sturm-sequence check instead of SciPy's `eigsh`.
19. Pushover: the yield-surface gradient keeps the signs of the forces. PyNite's `SteelSection.G`
    takes absolute values, so a hinge with a negative moment, or with its axial force and moment of
    opposite signs, flows the wrong way: its forces leave the surface, and its plastic deformation
    reads as unloading.
20. Pushover: a hinge that unloads is marked elastic and the step accepted. PyNite reruns the step
    for as long as any hinge unloads, which with item 19 is until `max_iter` runs out.
21. Pushover: the fraction of a step that reaches the surface is found by bisection along the signed
    force path. PyNite's `_load_step_ratio` works on absolute forces and increments, and its regula
    falsi restarts from 1 instead of the upper bound, so it can fail ("Unable to determine the
    fraction of the pushover load step").
22. Pushover: an end within 1e-8 of the surface counts as plastic, the same band the step cut uses.
    PyNite calls it elastic below exactly 1, so a hinge that lands just short of the surface stays
    elastic for a whole step.
23. Pushover: with P-Delta, a piece's axial force is (f_j - f_i)/2; PyNite's pushover uses
    f_j - f_i, twice the force.
24. Pushover: enforced displacements are applied once, with the primary loads. PyNite adds them
    again on every trial step (and on every undo of one).
25. Pushover: a mechanism ends the push with its collapse load factor; PyNite raises an error.
26. Pushover: `steps` sets the step size and the push combination's factors are its whole push;
    PyNite takes the push combination's first factor as the step. The trace callables become the
    control displacement and the hinge list. A primary state past the yield surface is refused.
27. Pushover: the drift limit (Φ ≤ 1.01) and the stiffness stop (1/10 000 of the initial) are new;
    PyNite has neither, so where a mechanism leaves a small stiffness its push runs on.
28. A linearly varying member load over a member that nodes split, covering a whole piece from end
    to end: PyNite's `PhysMember.descritize` gives that piece the wrong end intensity (its
    interpolation reads `w1` after overwriting it), so its answer depends on where the member is
    split. The port slices the load correctly; built as separate members, PyNite agrees with it.
29. Modal: a mode whose translations are all round-off (a pure torsional mode) is signed by its
    largest rotation, so its sign does not depend on round-off.

## Reference tests

`crates/structure/tests/oracle/` holds cases (a space frame with releases and springs, tension-only
bracing, a chassis, a quad plate with stiffener beams, P-Delta runs of a swaying table frame and of
the bracing, and modal runs of the chassis, the space frame and the plate) whose `expected.json` is
written by PyNite 3.2.1 and compared to 1e-6 relative (modal: frequencies, and the shapes of modes
whose frequency is not repeated; the modal cases take J = Iy + Iz and their mass from self-weight and
node loads, where PyNite's mass is right);
PyNite's AISC second-order benchmark tests and its modal tests are ported too; closed-form beam, spring, offset and plate cases are in the
crate's tests. Where stock PyNite is wrong, the reference is PyNite with the port's corrections
(`tools/pynite-oracle/pynite_fixes.py`, `expected.json` marked `"fixed": true`): a portal's and a 3D
frame's full pushover collapse, a channel's torsional mode, and a split member under a varying load.
`oracle/pushover-moment-frame-elastic` is PyNite's moment frame pushed to just before its first hinge
(where stock PyNite is still right); the plastic collapse loads are closed
forms (propped cantilever 6Mp/L with its first hinge at 16Mp/3L, fixed beam 8Mp/L, a portal frame's
combined mechanism, axial yield, a hinge on the axial-moment surface, P-Delta equilibrium in the
deflected shape), and PyNite's two pushover examples are checked against their collapse loads and
the yield surface. See `tools/pynite-oracle/README.md` (hand-run, never part of CI).

## Credit

The solver adapts PyNite, copyright (c) 2018 D. Craig Brinck, MIT licence; the notice is in
`crates/structure/src/lib.rs`, and each ported file names the PyNite module it adapts. The tests
adapt PyNite's `Testing/` suite.
