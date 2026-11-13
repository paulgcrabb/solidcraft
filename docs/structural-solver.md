# Structural solver

`simulation.structure.solve` solves a linear-elastic structure by the direct stiffness method:
3D frames of beam members, springs, supports, and quad and rectangular-plate shells, under node,
member, self-weight and pressure loads, for any number of load combinations. It is a command only
for now (no panel, no results display); the same JSON reaches it from scripts, the CLI, the
control channel and MCP. The solver is the crate `crates/structure`, a Rust port of
[PyNite](https://github.com/JWock82/PyNite) 3.2.1.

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

## What it does not solve

Nonlinear or large-deflection behaviour, buckling, dynamics and vibration, thermal loads, fluids,
solid (3D continuum) elements, contact, or code checks of any kind. Results are only as good as
the assumptions: linear elastic material, small deflections, Euler-Bernoulli beams (no shear
deformation), DKMQ quads and 12-term plates. It reads no bodies from the design yet; you describe
the structure in the model JSON.

## Units and signs

Newtons, millimetres, MPa (N/mm2) and N*mm; angles in radians (`rotation_deg` in degrees).
Global axes are the design's, Z up.

- **Axial force is positive in compression** (PyNite's convention). A spring's reported force
  follows the same sign.
- Member local axes are PyNite's: x runs from node `i` to node `j`; the default local y and z follow
  from `rotation_deg` (a member along global X has local y along global Y). `local_y` sets the
  local y direction directly.
- Reactions and displacements are in global axes (DX DY DZ RX RY RZ); member stations are in local
  axes. Quad and plate forces are per unit length in the element's local axes, with local
  z = x cross (n - i).
- `weight_density` is **weight per volume** in N/mm3, not mass density. Self-weight is
  `factor * weight_density * A`, with no g. Convert from a mass density with
  `density_kg_m3 * 1e-9 * 9.80665`; steel at 7850 kg/m3 is 7.698e-5.

## The model

A JSON object (names are yours; every reference is checked):

```
nodes          {name: {x, y, z}}
materials      {name: {e, g, nu, weight_density, fy?}}      plates and quads use E/2(1+nu), not g
sections       {name: {a, iy, iz, j}}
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

The default load case is `"Case 1"`. With no `combos`, the solver uses `"Combo 1"` = 1.0 x `"Case 1"`.

Command parameters: `model`, `combos` (names to solve, default all), `check_statics` (report a
combination whose statics residual exceeds 1e-6 as an error), `hold_loose_rotations`, `stations`
(default 11, 2 to 1001, stations along each member). The result gives, per combination, either
`ok` (displacements, reactions, member stations of axial, shear, torque, moment and deflection,
spring forces, shell forces at the centre and corners, the statics check, iterations) or `error`
(a combination that is unstable or does not converge fails alone). A malformed model is the
command's error.

### Worked example: a cantilever

A 1000 mm round tube 25.4 x 1.6 (A = 119.63 mm2, I = 8508.8 mm4, J = 2I), steel (E = 210000,
G = 81000), fixed at A, with a 100 N load along -Y at B:

```json
{"command": "simulation.structure.solve", "params": {"model": {
  "nodes": {"A": {"x": 0, "y": 0, "z": 0}, "B": {"x": 1000, "y": 0, "z": 0}},
  "materials": {"steel": {"e": 210000, "g": 81000, "nu": 0.3, "weight_density": 7.698e-5}},
  "sections": {"tube": {"a": 119.63, "iy": 8508.8, "iz": 8508.8, "j": 17017.6}},
  "members": {"M1": {"i": "A", "j": "B", "material": "steel", "section": "tube"}},
  "supports": {"A": [true, true, true, true, true, true]},
  "node_loads": [{"node": "B", "dof": 1, "p": -100}]
}}}
```

The tip deflects PL3/3EI = 100 x 1000^3 / (3 x 210000 x 8508.8) = 18.655 mm, so `Combo 1` reports
B's DY = -18.6548 and a rotation of -0.02798 rad about Z (PL2/2EI). The reaction at A is FY = +100 N
and MZ = 100000 N*mm. The solver returns exactly these numbers.

## Limits

Nodes at most 100 000; elements (members, springs, plates and quads together) at most 200 000;
load entries at most 1 000 000; combinations at most 1 000; tension/compression iterations at
most 30. The stiffness matrix is stored as a skyline and its size is checked before it is
allocated: at most 2 GB natively, 512 MB in the browser build. Every input number must be finite.
A model over a limit is refused with the limit named; nothing panics.

## Differences from PyNite

1. Every singular structure is refused and its free motion named, even where PyNite would solve
   a consistent singular system.
2. A plate's twisting moment Mxy follows plate theory (G t3/12); PyNite's is 1/(1 - nu^2) higher.
   The Mxy terms of plate shears follow.
3. Stiffness modifiers `kx_mod` and `ky_mod` are refused on rectangular plates (PyNite applies
   them to moment recovery but not stiffness), and unequal `kx_mod` and `ky_mod` are refused on quads.
4. Like PyNite, quads and plates hold each node's rotation about the element normal with a weak
   drilling spring, so a folded or warped shell carries a small statics residual (about 4e-6 on a
   folded angle). `check_statics` turns that into an error.
5. `hold_loose_rotations` (off by default): at a node with no rotational support, where the member
   ends' moments are the only rotational stiffness and equilibrium makes them zero, the three
   rotations (or only the free directions, when they are global axes) are held and those end
   moments released, instead of the structure being reported unstable. Pin-jointed trusses and
   frames of released members then solve. The held nodes' reactions are checked afterwards.
6. Rigid end offsets (`offset_i`, `offset_j`) and `local_y` exist here and not in PyNite.
7. `weight_density` is weight per volume (see Units and signs).

## Reference tests

`crates/structure/tests/oracle/` holds cases (a space frame with releases and springs, tension-only
bracing, a chassis, a quad plate with stiffener beams) whose `expected.json` is written by PyNite
3.2.1 and compared to 1e-6 relative; closed-form beam, spring and plate cases are in the crate's
unit tests. See `tools/pynite-oracle/README.md` (hand-run, never part of CI).

## Credit

The solver adapts PyNite, copyright (c) 2018 D. Craig Brinck, MIT licence; the notice is in
`crates/structure/src/lib.rs`, and each ported file names the PyNite module it adapts.
