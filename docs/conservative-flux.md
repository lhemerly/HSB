# Conservative tetrahedral face flows

`hemo_fields::conservative_flux` projects supplied nodal velocity into one signed
flow per tetrahedral face, with a bounded least-change correction. It supplies a
local mass-balance step needed before future 3D exchange with circulation. It is
not a Navier–Stokes solver, a trained surrogate, or a coupled time integrator.

`FluxTopology` borrows the admitted immutable SI `TetrahedralMesh`. It preserves
vertex and cell order, constructs lexicographically ordered unique faces and
records exact correspondence to the existing boundary order. A face's positive
flow leaves its owner (the lower cell index) and enters its neighbour. The same
number appears with opposite signs in the adjacent cells' balance equations.

Every boundary face has an explicit `BoundaryFlux`: `Prescribed(VolumeRate)` or
`Correctable`. A prescribed value replaces the integrated input velocity and is
preserved bit-for-bit. Use zero for impermeable wall/symmetry faces. A correctable
outlet allows its flux to change; this is not a pressure, impedance, backflow or
flow-split condition. Preserving only the normal integral does not enforce
tangential no-slip. There are no inferred inlet/outlet labels.

The starting flow is the exact triangular P1 integral of supplied velocity,
after explicit boundary replacement. Let B be the cell/face signed incidence
matrix, q0 that starting flow and W a positive diagonal matrix on adjustable
faces. The module minimizes

```
sum_f (q_f - q0_f)^2 / (2 w_f)
subject to B q = 0 and prescribed boundary values.
```

It solves `B W B^T phi = -B q0`, then sets `q = q0 + W B^T phi` on adjustable
faces. The geometric weight is `w = face_area / normal_distance`, where distance
is the sum of adjacent cell-centroid distances to the face plane. This is a
regularization choice, not hydraulic conductance. The dual potential has units
m²/s and is **not pressure**. Weighted conservative flux postprocessing has a
published numerical precedent in [Odsæter et al., 2016, §§3.1–3.2](https://arxiv.org/html/1605.04076v2).
That paper concerns flow/transport in porous media; it does not validate this
implementation or cardiovascular predictions.

Each disconnected cell component is treated independently. A component without
a correctable boundary must have compatible total prescribed flux; otherwise
the call fails. One multiplier is anchored per closed component. No source or
sink is silently added. Compatibility and final cell balances use the reported
absolute-plus-relative tolerance, so floating-point results are not advertised
as exact incompressibility.

The normalized conjugate-gradient solve uses a zero-fill incomplete Cholesky
preconditioner, with at most one lower coefficient per internal face. It has
explicit iteration and face/coefficient-visit limits. It checks finite arithmetic, replaces the
recursive residual periodically, checks the true residual before accepting and
checks every original cell equation afterward, including anchored equations.
Cancellation is checked between bounded traversals and in face loops; topology
sorting and individual allocation are not interruptible. Construction limits
bound cells, unique faces and temporary face records. They are not a process-RSS
or wall-time guarantee. Failed calls do not mutate mesh, input velocity or any
previous result.

The output contains initial/corrected face flows, per-cell imbalance, multiplier
and correction/work diagnostics. Boundary flows are available in original mesh
boundary order. **Nodal velocity is unchanged.** Corrected face flows cannot be
substituted for a differentiable nodal field in WSS calculations or combined
with original pressure to claim conservative pressure work. Momentum, pressure
feedback, a volume velocity reconstruction and conservative 3D time-stage
integration remain unfinished.

## Research workflow

```
cargo +1.99.0 build --release --locked -p hemo-fields --example conservative_flux
target/release/examples/conservative_flux fixture NEW_DIRECTORY
target/release/examples/conservative_flux INPUT.vtu REQUEST.json NEW_DIRECTORY
```

The strict `hemo-conservative-flux-request-v1` request supplies explicit coordinate
and velocity scales, a selected velocity array, the complete canonical boundary
vertex triplets with labels, and one `zero`, `preserve_input` or `correctable`
rule for each used label. Source status must be `declared_unverified`. Input and
configuration bytes are bounded; existing output directories are rejected.
Binary arrays are little endian. `boundary.f64` uses NaN only as the output-file
sentinel for a correctable face; prescribed inputs must be finite. No pressure
is read or generated.

The public coronary experiment preserves the imported first-snapshot inlet
fluxes, prescribes wall flow zero and allows the seven other ports to adjust.
These are explicit research boundary choices, not the original closed-loop
simulation's Neumann conditions. The full frozen volume is used, with declared
CGS scales; physical unit/time certification remains unresolved. Independent
validation reconstructs topology and geometry, integrates input fields, checks
all original cell constraints and quadratic stationarity, and uses a separate
dense direct solve on small free/closed/mixed-boundary fixtures. This establishes
the stated flux correction, not a new solution of the original CFD model.

## Acceptance evidence

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/conservative-flux-checks.json) pins 296 source files,
including four additions and one module export change; the other 291 preceding
sources are unchanged. Fourteen commands pass, including 33 focused field tests
on each of Rust 1.99/1.88 and workspace lint/format checks. No new full-workspace
test or GPU-run claim is made. The [independent record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/conservative-flux-independent.json)
contains 42 comparisons across three synthetic boundary cases and the full
coronary volume. Six rejection guards pass; all 44 binary files and four
numerical reports repeat exactly, with only report wall times excluded.

On 583,400 cells and 1,187,787 unique faces, 1,132 iterations reduce maximum cell
imbalance from 5.287817270451441e-9 to 9.004682386664643e-18 m³/s under the
declared scales. The face-flow correction has relative L2 magnitude 1.082227%.
The recorded projection takes 27.96 seconds on CPU, excluding topology creation
and output serialization. This is not millisecond or complete-pipeline acceptance.
The failed initial Jacobi attempt, its exact source snapshot and its work-limit
error are retained alongside the accepted incomplete-Cholesky run.
