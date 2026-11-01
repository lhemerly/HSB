# Published active-ventricle benchmark

The next integration uses the existing svMultiPhysics
[active Holzapfel–Ogden LV case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/struct/LV_HolzapfelOgden_active),
associated with case 1A of Aróstica et al.,
[A software benchmark for cardiac elastodynamics](https://doi.org/10.1016/j.cma.2024.117485).
It supplies an idealized ventricular mesh, fiber/sheet directions, anisotropic
tissue, viscosity, Robin support and prescribed pressure/active-tension curves.
The pressure is deliberately nonphysiological. Electrical activation and a
circulation circuit are not part of this case.

All eleven original files are [bundled](../examples/svmultiphysics-active-lv/input/)
and identified by the [source manifest](evidence/svmultiphysics-active-lv-reference.json),
pinned to revision `100b5ac4ea54e501e7750efb669339c63963fc14`.
This avoids rebuilding a ventricular model from scratch or requiring a Python
preparation step for the eventual runtime interface. The native executable and
its MPI/VTK runtime remain separate trusted dependencies.

The geometry has 4,577 vertices and 17,625 linear tetrahedra. Native inputs and
output fields use SI: coordinates/displacement in m, time in s, velocity in m/s
and stress/tension in Pa. Native output serializes coordinates as Float32;
geometry admission and P1 gradients use the original Float64 mesh coordinates.

## Observed startup

The unchanged one-step case runs through the source-pinned native solver and
converges after three iterations. Its final printed relative residual is
3.642e-11 against 1e-9. All **eight upstream field gates pass**, with zero
failed components, and native time is exactly 0.001 s. The tolerance values and
tested fields come from the pinned upstream `conftest.py` and `test_struct.py`;
their duplicate Jacobian entry is evaluated once.

The [startup record](evidence/active-lv-startup-native.json) binds original
inputs, native build/run identity and comparison. Active tension is still zero
at this first step. This proves a startup regression, not contraction dynamics.
The bounded Rust mesh decoder also accepts this mesh and reproduces the native
cell ordering and Float32 coordinate serialization.

## Independent cycle comparison

The authors' [published dataset](https://zenodo.org/records/14260459) includes
displacement trajectories from multiple implementations. Its ZIP is
23,180,741,494 bytes. HTTP range retrieval recovered the central directory and
small time-curve files without downloading the complete archive. Content ranges,
local hashes and individual ZIP CRCs are checked; the published whole-archive
MD5 is **not verified**. The [range manifest](evidence/cardiac-benchmark-reference-ranges.json)
records that boundary.

The decoder permits only the required NumPy numeric reconstruction helpers,
rejects arbitrary pickle globals/external references, bounds values and shapes,
and writes numeric JSON. It never extracts ZIP paths. Positive numeric fixtures
and rejection controls for arbitrary globals, object scalars, nonfinite arrays
and oversized arrays pass.

The [comparison protocol](evidence/active-lv-comparison-protocol.json) selects
eight other solver groups, excluding all SimVascular variants. It uses their
componentwise median at 99 exact shared times from 0.01 to 0.99 s. Endpoints
are excluded because some supplied curves use 0.001/0.999 instead of 0/1 s.
P1 interpolation samples both published probe coordinates, with no nearest-node
substitution or time adjustment. The declared per-probe comparison limits are
5% relative vector-trace L2 and 0.5 mm maximum vector difference. Inter-solver
envelopes are descriptive and do not represent measurement uncertainty.

One-second native experiments use 200 steps at 5 ms as a practical initial
time grid; the original 1 ms setting is also available for a finer run. Full
cycle execution, independent trajectory agreement and the Rust contraction
feature remain under assessment. Temporal/spatial refinement and medical
validation remain open even if the trajectory comparison passes.

## Reproduce the development run

```sh
python3 scripts/run_active_lv_benchmark.py \
  ../validation/svmultiphysics-source-build-v1 \
  ../validation/lv-coupled-release-v3 \
  examples/svmultiphysics-active-lv/input /tmp/new-active-lv-startup
# Add --steps 200 for the one-second 5ms experiment,
# or --steps 1000 for the original 1ms time grid.
```

The runtime baseline supplies trusted local MPI/VTK paths. Original/effective
inputs, solver/build identity, all native outputs, logs and a receipt are
retained. Full-cycle bounds are 1,800 CPU seconds, 2,100 wall seconds, 8 GiB
address space and 128 MiB per file; at least 8 GB free disk is required. These
are computation bounds, not process isolation or physical acceptance.
