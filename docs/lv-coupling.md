# Native LV and circulation coupling

`hemo-sim couple-lv` runs a bundled idealized passive left ventricle with
**svMultiPhysics and svZeroDSolver exchanging wall flow and endocardial pressure
inside the native solver**. Rust admits the pinned inputs, launches the process,
retains its records, converts the printed circuit data to SI and creates an
offline deformation/circuit report. No Python interpreter is needed at runtime.

This feature reproduces the upstream **three-step, 0.03-second startup**. It is
useful as a reproducible integration example. It does not implement a complete
cardiac cycle, valves, active contraction or a physiological circulation model.
The existing four-chamber 0D workbench is a separate case.

## Run

Build Heart and supply trusted Linux native solver/runtime dependencies. The
following paths match the local source builds used for the retained evidence;
the destination must be new:

```sh
cargo build -p hemo-sim --release --locked --offline
target/release/hemo-sim couple-lv \
  --solver ../validation/svmultiphysics-source-build-v1/build/bin/svmultiphysics \
  --case-dir examples/svmultiphysics-lv-coupled \
  --runtime-prefix ../validation/svmultiphysics-image/inspect/openmpi \
  --library-dir ../validation/svmultiphysics-image/inspect/openmpi/lib \
  --library-dir ../validation/vtk-install-4f02ae8/lib \
  --build-record ../validation/svmultiphysics-source-build-v1/build.json \
  --zero-d-library ../validation/svzerod-native-interface-build-v2/build/libsvzero_interface.so \
  --zero-d-build-record ../validation/svzerod-native-interface-build-v2/build.json \
  --output /tmp/heart-lv-coupled
```

Open `/tmp/heart-lv-coupled/index.html`. The page includes three rotatable
deformation frames, circuit pressure/flow values and retained artifact links.
The original inputs remain under `original-case/`; the effective inputs and raw
native results are under `case/`. The only XML change relocates the shared
library to `./libsvzero_interface.so`, copied into that case directory. Every
original/effective input is checked again after execution.

`--zero-d-library` is required. Both build records are optional for execution;
the independent audit below requires both. The svMultiPhysics record must match
the pinned build profile and executable hash; the 0D record must match its pinned
archive profile and copied library hash. These records bind identities and are
not authenticated provenance or proof of the complete loaded dependency tree.
Linux process limits are 90 CPU seconds, 120 wall seconds, 8 GiB address space
and 128 MiB per file, using `prlimit`. These are resource limits, not isolation
from the caller's privileges. Use trusted native code and cases.

## Case and observed acceptance

The [upstream case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/struct/LV_NeoHookean_passive_sv0D)
uses 618 vertices and 1,977 tetrahedra, an isotropic NeoHookean solid with ST91
dilational penalty, E = 10 kPa, Poisson ratio 0.483333 and density 1,000 kg/m³.
The base is fixed. The semi-implicit native interface exchanges flow with the
`LV_IN` circuit block and applies its returned follower pressure on the
endocardium.

The circuit has one pressure source and one resistor. Its source ramps to
1 MPa at 0.1 seconds; resistance is 10¹⁰ Pa·s/m³. These large synthetic values
approximate prescribed filling flow and must not be interpreted as
physiological source pressures. The upstream three-step input is preserved.

The source-matched svMultiPhysics build and the existing svZeroDSolver v3.2
native interface completed this case locally. The [evidence record](evidence/svmultiphysics-lv-coupled-native.json)
and [exact final native VTU](evidence/svmultiphysics-lv-coupled-native-result.vtu)
retain the following scoped checks:

- All eight original upstream field gates pass: **0 / 21,630 failed components**,
  with geometry/order unchanged and final native time 0.03 seconds.
- All three saved frames have positive reconstructed P1 Jacobians.
- Final printed nonlinear relative residuals are 1.162e-11, 7.925e-11 and
  1.039e-10, below the unchanged 1e-9 limit.
- **Three initial-iteration linear solves warn that they did not converge.**
  Later nonlinear iterations reach the reported residuals. This coupling
  regression permits and records those initial warnings; the stricter
  prescribed-inflation command continues to reject every linear failure.
- An independent surface integral uses deformed triangle areas, outward normals
  derived from adjacent solid tetrahedra, and native velocity converted to m/s.
  Lumen inflow agrees with every printed 0D flow within six-significant-digit
  rounding bounds. The circuit pressure drop also agrees with `R × Q` within
  those bounds. These are instantaneous interface/algebra checks, not a temporal
  convergence or integrated volume-conservation study.

| Step end | LV pressure | LV flow | Maximum displacement |
| --- | --- | --- | --- |
| 0.01 s | 1.43786 Pa | 9.99986e-6 m³/s | 5.27532e-6 m |
| 0.02 s | 3.73244 Pa | 1.99996e-5 m³/s | 2.16462e-5 m |
| 0.03 s | 7.99689 Pa | 2.99992e-5 m³/s | 5.09134e-5 m |

## Units and native time labels

Input uses upstream CGS units. Native mesh coordinates and displacement are
written in original mesh metres; velocity remains cm/s and stress remains
dyne/cm². Circuit pressure is multiplied by 0.1 to obtain Pa and flow by 1e-6
to obtain m³/s. The mixed-unit native VTU is retained unchanged.

The pinned [native writer](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/Code/Source/solver/svZeroD_interface.cpp)
writes the advanced final 0D state before incrementing `svZeroDTime`. Its raw
table therefore labels the three states 0, 0.01 and 0.02 seconds. `circuit.json`
retains those labels as `native_reported_time_s` and exposes the corresponding
step ends as `state_time_s`: 0.01, 0.02 and 0.03 seconds. This mapping is explicit
and tied to this source pin; it must be reviewed for another solver revision.

## Independent development audit

With NumPy available, run against a retained case produced with both build
records. The audit output path must be new:

```sh
python3 scripts/audit_lv_coupling.py /tmp/heart-lv-coupled /tmp/heart-lv-coupled/audit.json
python3 scripts/test_lv_coupling.py /tmp/heart-lv-coupled
node scripts/test_svmultiphysics_lv_report.js /tmp/heart-lv-coupled
```

The audit binds originals, effective inputs, library/build/run records, native
log and output hashes; checks final reference fields, all three displayed
displacement arrays, times, pressure/flow, Jacobians and report data; and
independently reconstructs wall flux and circuit balance. Corruption controls
reject all eight changed reference fields, wrong time/unit conversions, failed
final residuals, changed inputs/library/build records and changed displayed
pressure even when report hashes are recomputed. The Node check exercises
controls and data with DOM/canvas stubs; **browser appearance remains unverified**.
Python and Node are development checks only.

## Pending work

- Resolve initial linear warnings and investigate the effective coupling solve
  before asserting robustness on larger or longer cases.
- Extend the separate finite-pressure filling checks through accepted temporal
  and spatial refinement, then full filling/ejection cycles with justified
  circuit parameters. One-second filling now has scoped integrated volume checks.
- Add active/anisotropic tissue, valves and electrical coupling using established
  solver capabilities and their own reproduced references.
- Map reviewed anatomy, boundaries and measurements into the native path and
  validate each medical application independently.

The failed prescribed-inflation [temporal studies](lv-inflation.md) remain
failed. This separate startup regression does not resolve them or establish
medical reliability.

The separate [finite-pressure filling command](lv-filling.md) now runs one second with pressure/resistance controls, all-step interface and integrated volume checks. It uses a different source/resistance case; the original stiff-circuit warnings remain unresolved, and filling temporal acceptance still fails velocity reduction.
