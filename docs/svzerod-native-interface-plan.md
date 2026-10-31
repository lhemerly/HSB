# Native svZeroDSolver coupling-interface experiment

The standalone wheel backend executes a complete 0D case; its public Python
`Solver` binding does not expose the native interface's state or step functions.
The pinned source also provides a separate shared-library interface using
`std::string` and `std::vector` arguments despite C-linkage symbol names. A
caller needs compatible C++ ABI, explicit time and parameter management, and
both the state and derivative vector for a trial rollback. This experiment
tests that interface in a separate process, without connecting Heart to it.

Build the native interface from the byte-verified pinned source archive and
extracted sources, the upstream-pinned nlohmann JSON 3.11.2 single header,
and an Eigen 3.4.0 tree. Record all source and dependency file hashes and the
compiler and build outputs. The Eigen tree comes from a previously inspected
container image; its upstream release bytes have not been independently
verified. This is not the earlier published Python wheel build.

Use the pinned upstream interface test 03 RCR and its supplied state,
derivative, pressure/flow parameters, and first time window. Before running,
require: matching time grids; finite complete output; repeat of the first
window after a different trial when the original state, derivative and input
parameters are restored within `1e-12` normalized; a materially different
pressure in the changed-input trial; and agreement of the two committed-window
end pressures with an independently evaluated exact linear-input RCR solution
within `1e-5` of the larger of one and the exact pressure magnitude. The
second committed window starts from the first window's final full state and
derivative. Record all raw values, residuals and failures. The exact solution
uses the same prescribed linear inflow, RCR constants and initial capacitor
pressure; it is independent of the solver's time integrator.

This is one source-informed synthetic test, not evidence that every native
state, parameter or internal cache can be rolled back, that a C ABI is stable,
or that Heart's FSI/circulation exchange is correct. The native interface has
not been wired into Heart; source numerical units and clinical applicability
remain unverified.

## Observed result

The native interface built successfully with GCC 16.2.1 and passed the
declared synthetic RCR experiment. Restoring both state vectors and the
original input parameters after a changed trial reproduced the full first
window, terminal state and terminal derivative exactly. The changed trial
altered the final pressure by `1732.60` in source numerical pressure units.
The largest time-grid error was `2.89e-15`; the two endpoint pressures differed
from the independent analytic solution by `3.93e-10` and `4.17e-10` on the
declared pressure scale. A separate 50-digit decimal calculation and controlled
mutations checked the reported trajectories, states, derivatives, boundary
flows, grid and analytic values. A repeat produced identical probe output.
The source's unmodified interface test 03 was also compiled and passed: its
reported mean pressures were `-38690.2` and `-39911.3`, within its own 5%
regression bounds. This upstream check was run after the declared experiment
and is separate from its stricter analytic and replay checks.

The [receipt](evidence/svzerod-native-coupling.json) pins the build, source,
dependencies, probe, outputs and audits. The result establishes a useful
external coupling primitive for this one RCR fixture. It is not a general
rollback guarantee, a Heart integration, an FSI comparison or clinical
validation. In particular, callers must restore changed parameters as well as
state and derivative and supply the correct external time. The native API uses
C++ standard-library objects across the shared-library boundary, has no tested
stable C ABI here, and must not be used with incompatible C++ runtimes.

To reproduce, supply the pinned source archive and its extracted tree, an
Eigen 3.4.0 include directory and the
[nlohmann JSON 3.11.2 single header](https://github.com/nlohmann/json/blob/v3.11.2/single_include/nlohmann/json.hpp)
under `nlohmann/json.hpp`. The builder verifies the source archive, all C++
source/header files and the JSON header; it records the Eigen tree rather than
asserting it is byte-identical to the official release. Choose fresh paths:

```sh
python3 scripts/build_svzerod_native_interface.py /path/to/svzerod-3.2-source.tar.gz /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d /path/to/eigen3 /path/to/json-include /tmp/heart-svzerod-native-build
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/svzerod_native_coupling_probe.cpp -ldl -o /tmp/heart-svzerod-native-probe
/tmp/heart-svzerod-native-probe /tmp/heart-svzerod-native-build/build/libsvzero_interface.so /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d/tests/test_interface/test_03/svzerod_3Dcoupling.json > /tmp/heart-svzerod-native-trial.json
python3 scripts/audit_svzerod_native_coupling.py /tmp/heart-svzerod-native-trial.json /tmp/heart-svzerod-native-audit.json
python3 scripts/test_audit_svzerod_native_coupling.py /tmp/heart-svzerod-native-trial.json
```

The local build and raw synthetic trajectories are retained outside the
checkout under `validation/svzerod-native-interface-build-v2` and
`validation/svzerod-native-coupling-probe-v2.json`.
