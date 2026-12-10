# PyNite oracle

Reference values for `crates/structure/tests/oracle/*/expected.json` come from running
[PyNite](https://github.com/JWock82/PyNite) 3.2.1 (MIT) on each case's own `model.json`, the JSON
form of `solidcraft_structure::Model`. Hand-run only; never part of CI or the build.

## Running it

```sh
python3.11 -m venv venv && venv/bin/pip install PyNiteFEA==3.2.1
venv/bin/python -I tools/pynite-oracle/solve.py crates/structure/tests/oracle/tension-only-bracing/model.json \
    > crates/structure/tests/oracle/tension-only-bracing/expected.json
```

`crates/structure/tests/oracle.rs` analyses every case and compares every number to 1e-6 relative
(absolute floor 1e-9 x the largest value of that quantity; translations and rotations, forces and
moments are separate quantities). Numbers are written to 10 significant digits to keep the fixtures small.

## What it writes

`{"source": "PyNite 3.2.1", "combos": {...}}`; per combination: node displacements, reactions
(supported, spring-supported and enforced nodes), per member 11 stations (0, L/10 ... L) of axial,
shear y/z, moment y/z, torque and deflection x/y/z, and local quad and plate results at fixed points.
It runs `analyze` when any member, spring or support spring is tension/compression-only or
one-way, otherwise `analyze_linear`. With `--p-delta` (after the model path) it runs `analyze_PDelta`
instead and adds `"analysis": "P-Delta"`, which makes the test solve that case with `p_delta`.
With `--modal MODES COMBO DIRECTION GRAVITY` it runs `analyze_modal` (one mode more, to know the
next frequency) and writes the settings, frequencies, `next_frequency` and the mode shapes, signed
as the port signs them and with enforced degrees of freedom at 0. Give modal cases J = Iy + Iz (the
port's torsional mass is (Iy + Iz)/A, PyNite's J/A) and mass from self-weight and node loads only:
PyNite's lumped member-load mass is wrong unless the member is 1 long.
With `--pushover PUSH_COMBO STEPS [NODE DOF]` it runs `analyze_pushover` (steel sections from each
member's section and material, which need `zy`, `zz` and `fy`; the push combination's first factor
must be 1) and writes `"analysis": "Pushover"`, the settings, the final state of every primary
combination, its load factor and, with NODE DOF, that displacement after every step. Only push a
case short of its first hinge, or one whose hinges carry a single positive force: PyNite's yield
surface gradient drops the force signs, so past such a hinge its answer leaves the surface (see
`docs/structural-solver.md`, differences 19 to 25). A push PyNite cannot finish is refused.

With `--fixed` it first applies `pynite_fixes.py`: PyNite with the port's corrections, changed for this
process only (nothing on disk). Modal mass takes the torsional mass from (Iy + Iz)/A and lumps member
load mass by the lever rule; a split member's varying load is sliced with the right end intensities;
and `--pushover` runs a corrected pushover built from PyNite's own element matrices (signed gradient,
unloading, step cut, plastic band, P-Delta axial force, enforced displacements, mechanism, drift and
stiffness stops), which also writes the status, the hinges and, not compared, the largest Phi after
every step. Use it where stock PyNite is wrong, so the port is still checked against an independent
implementation; the file is marked `"fixed": true`.

## Refused models

Exit code 2 with a message for what PyNite cannot represent: a member `local_y`, non-zero member
offsets, plate `kx_mod`/`ky_mod` other than 1.

## Deliberate differences the comparison respects

- Plate (`Plate3D`) twisting moment Mxy and plate shears are left out: this port follows plate
  theory, PyNite over-reports Mxy by 1/(1 - nu^2).
- Cases are fully restrained: this port refuses singular structures even with a consistent load.
- Stations avoid exact interior split nodes (this port takes the following sub-member there).
- PyNite's global plate and quad results crash under numpy 2, so only local results are used.
- A symmetric X-brace frame under gravity alone makes PyNite's tension-only iteration oscillate
  ("diverged"), so the bracing case has no gravity-only combination.

## Cases kept outside the repo

`SOLIDCRAFT_ORACLE_DIR=<folder> cargo test -p solidcraft-structure --test oracle -- --nocapture` also
checks every case folder under `<folder>` (`model.json` + `expected.json`, as above) and prints one
line per case: match, the first mismatch, or the port's refusal. A folder holding
`export-mismatch.txt` is skipped. Use it for models that must not be committed, such as private
designs; the tool's `build()` and `results()` can be imported (`main()` runs only as a script).

Member results share a floor by unit (forces, moments, deflections), as node results do, so a
quantity that is zero throughout a case is not compared at round-off level.
