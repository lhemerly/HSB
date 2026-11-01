# Reusing the native TTP model with an appropriate ionic time step

The native Ten Tusscher–Panfilov 2006 epicardial cell model agrees with the
independent CellML equations distributed by CEPS. The main discrepancy found
here was the **1 ms integration step inherited by the original slab**, rather
than a need to replace its ionic equations. HEART's activation experiment now
uses the existing svMultiPhysics `Time_step_for_integration` option at
**0.01 ms by default**, while keeping the tissue/mechanics step at 1 ms.

This is a practical improvement to an established implementation. It does not
claim a new numerical method or state-of-the-art performance. A cell comparison
does not validate propagation, tissue mechanics, a heartbeat or medical use.

## Independent reference and protocol

The reference files come from the [CEPS 25.07.04 source archive](https://files.inria.fr/ceps/sources/ceps-25.07.04.tar.gz),
SHA-256 `3baedc3e3b3da7fc8aee9861cb7879bbc1294834c6282258daad21956fe3670a`.
The archive was downloaded again and its selected files checked byte for byte
against the cached source. Its directory is named `ceps-25.10`; the archive hash
and declared version identify the pinned source. No release signature was
verified.

The sources are `tests/data/ode/cellMlModels/TTP06Epi.py`,
`tests/data/ode/TP06EpiRef.dat` and `tests/ode/TestIonicModels.hpp`. The archived
voltage reference contains 50,000 samples at 0.01 ms over 500 ms. Its generator
specifies SciPy VODE/BDF with absolute/relative tolerances of 1e-6. The archived
generator environment was not independently reproduced. The full CEPS tissue
executable remains unexecuted.

A separate development probe calls the retained svMultiPhysics TTP class and
its existing RK4/Rush–Larsen implementation. It replaces only the executable's
entrypoint when relinking retained native objects; no native numerical source
or production binary changes. Source profiles, object hashes, commands, logs
and the probe are recorded. This is a local build assertion, not authenticated
compiler or dynamic-library provenance.

All nineteen initial states match the CEPS-distributed Python model exactly.
The pulse is -52 pA/pF on [10,11) ms, with no stretch current. Three native
500 ms trajectories use steps 0.01, 0.005 and 0.0025 ms. They are compared at
the archived sample times without interpolation or timing adjustment. A
separate original-step diagnostic runs at 1 ms for only 20 ms.

Before evaluating the traces, the comparison uses the upstream-inspired
**first-100-ms discrete relative voltage L2 limit of 0.012**. CEPS's own test
uses a different integrator and quadrature, so this is not an exact replay of
its test. Full-duration differences are reported without adding a new pass
threshold. Successive full-trace voltage changes must decrease by a factor
below the declared 0.7 bound.

## Observed results

| Native ionic step | First-100-ms relative voltage L2 error | Maximum voltage difference over the available trace | Result |
| --- | --- | --- | --- |
| 1 ms, 20 ms duration | Not evaluated over 100 ms | 316.096 mV | Original coarse diagnostic; 20 ms relative L2 error 0.775 |
| 0.01 ms | 0.003271 | 2.931 mV | Pass, below 0.012 |
| 0.005 ms | 0.001656 | 1.488 mV | Pass |
| 0.0025 ms | 0.000843 | 0.758 mV | Pass |

The successive full-trace change ratio is **0.5034**, below 0.7. This measures
temporal sensitivity for the isolated model, not tissue-wave convergence.

Sixty frozen-state cases cover resting/activated voltages, two calcium levels
and inward/zero/outward currents. All **1,140 state-rate and gate-update
component checks pass**. Maximum state-rate difference is 7.11e-15; maximum
frozen-state gate-update difference is 1.11e-16. The verified reference rate
function is unchanged, using scalar math helpers for these scalar inputs.
The exact V=15 mV removable singularity is excluded; the native and archived
CellML expressions do not regularize that exact point. This remains a known
limitation rather than a newly solved numerical problem.

The [evidence record](evidence/native-ttp-ceps-reference.json) retains both the
large coarse-step discrepancy and the passing finer comparisons. The default
change addresses the observed ionic integration error. It does not resolve the
separate native structural stopping failure.

## Use and reproduce

The Rust [activation experiment](activation-slab.md) accepts
`--ionic-step-ms 0.01|0.1|1`. The default is 0.01. Select `1` explicitly to
reproduce the original thirteen-field startup gates. With a changed ionic
step, those original gates are marked **not applicable** and their field
deltas are retained. This prevents intentional input changes from appearing
as a passing regression or an unexplained regression failure.

```sh
python3 scripts/build_native_ttp_probe.py \
  ../validation/svmultiphysics-source-build-v1 /tmp/new-ttp-probe
python3 scripts/audit_native_ttp_reference.py \
  /tmp/new-ttp-probe ../validation/svmultiphysics-source-build-v1 \
  ../validation/ceps-tp06-source.tar.gz ../validation/ceps-source-25.07.04 \
  /tmp/new-ttp-comparison
```

These are development audit tools. The delivered Rust activation command needs
no Python interpreter. Production solver admission continues to require the
original pinned native build profile; this cell probe is not a production
solver. Independent propagation, spatial/temporal tissue checks, active LV and
circulation integration, reviewed patient inputs and medical validation remain
open.
