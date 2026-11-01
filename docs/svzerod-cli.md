# Local 0D circulation simulation

`hemo-sim` runs a caller-supplied **trusted native svZeroDSolver executable** on a supplied JSON circuit. It is a local Linux research feature: the Rust command starts the upstream C++ solver in a resource-limited process and produces time-series CSV, a summary and a provenance receipt. Python is not required at runtime. The solver is a separate dependency, not a new Heart numerical solver.

The included [four-chamber example](../examples/svzerod/four-chamber.json) is adapted from the upstream `piecewise_Chamber_and_Valve.json` regression input; only variable-based, all-cycle output settings were enabled. The upstream [BSD-3-Clause license](../examples/svzerod/LICENSE-svZeroDSolver.txt) applies to the example and solver. The circuit has four chambers, simplified valves and vessels; it is not a 3D anatomical heart or a patient-specific model. Its input units have not been independently established.

## Run

Build the Rust command and point it at a trusted native svZeroDSolver executable. The tested local build is described below; select a new output directory:

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim \
  --solver /path/to/svzerodsolver \
  --case examples/svzerod/four-chamber.json \
  --output /private/path/four-chamber-run \
  --units unverified \
  --provenance 'Synthetic svZeroDSolver v3.2 four-chamber example'
```

The destination is created exclusively with owner-only directory permissions on Unix and must not exist. A successful run contains `source.json` (the original input), `case.json` (the exact input sent to the solver), `output.csv`, `summary.json`, `plot.html`, `solver.log` and `execution.json`. The summary reports min/max/final values for each field and the time range. The self-contained offline plot lets you select a field and time range; it contains every admitted time-series value, with no unit conversion. Open `plot.html` locally in a browser. It has not yet been visually verified in this environment.

The receipt records the original and effective case hashes, explicit numeric changes, executable SHA-256, the hash of a `libsvzero_interface.so` alongside the executable if present, the caller's provenance label, output and plot hashes, limits and status. These hashes record identity; they do not prove that an executable or library is trustworthy or which dynamic libraries were loaded. The provenance label and unit declaration are caller assertions; neither calibrates or validates a case. Input, output, plot and logs may contain sensitive data. This runner is **not an approved path for identifiable patient data** and the output is not for diagnosis or treatment.

## Change a numeric input

For a research variation, append one or more `--set` arguments to the run command. Each argument uses a JSON Pointer to an existing numeric value, followed by `=` and a finite JSON number. For example, to change the included synthetic case's systemic artery resistance from 596.82 to 656.502 in its original, unverified numerical units, add:

```sh
--set '/vessels/5/zero_d_element_values/R_poiseuille=656.502'
```

The source file is not modified. Each pointer and its old and new value are recorded in `execution.json`; the original and modified cases are retained separately. At most 32 different pointers are accepted. Missing paths, nonnumeric values, duplicate pointers and changes that violate the runner's existing limits are rejected before the output directory is created. This is a generic numeric edit, not a parameter editor, unit conversion, calibration, uncertainty estimate or clinical recommendation. Confirm the field and units independently before interpreting a result.

The example change above was run on the bundled synthetic four-chamber case. A separate comparison confirmed that no other parsed JSON values changed, and its native solver output was byte-identical to the same input run through the svZeroDSolver v3.2 wheel. This checks parameter forwarding and regression for one case; both paths use the same solver implementation and provide no independent physiological validation.

## Compare two runs

After creating a baseline and a changed run from the same source case, compare them into a new directory:

```sh
./target/release/hemo-sim compare \
  --baseline /private/path/baseline-run \
  --candidate /private/path/changed-run \
  --output /private/path/comparison
```

Both runs must include the `source.json` and change records written by the parameter-change-capable runner; older runs without them must be rerun. The command rechecks each run's source, effective case, recorded changes and CSV hashes. It requires matching source and recorded solver identities, unit declarations, field names and exact time grids; it does not interpolate. A successful comparison contains `comparison.json` with maximum absolute, mean, root-mean-square and final differences for every field, and `comparison.html` with baseline and candidate traces. Differences are **candidate minus baseline** across all output samples, in unverified source numerical units. The offline plot contains all paired values and has not been visually verified in this environment.

These checks catch mismatches and accidental changes; receipts and hashes are not authenticated and do not establish which dynamic libraries actually ran. The comparison is not a sensitivity or uncertainty analysis, and it does not establish physiological accuracy, clinical benefit or a treatment recommendation. The files contain both runs' data and must be protected accordingly.

The runner accepts only `unverified` units and requires variable-based output, all cycles, every time point, fixed cycle count and no derivative or mean-only output. It checks the input size, duplicate JSON keys and cycle/sample bounds, and checks the returned CSV for finite values, complete equal time grids, field and row limits. These checks establish output shape and numerical finiteness only: they do not establish physical units, intended period, convergence, physiological accuracy or clinical validity. The output directory and a failure receipt remain after a solver failure. On Linux the process has 90 CPU seconds, 120 wall seconds, 3 GiB address space and 128 MiB per-file limits, via `prlimit`. These limits are not a security sandbox; native code runs with the caller's privileges. Only use trusted executables and cases.

## Tested native solver build

On this machine, the upstream v3.2 source archive and its C++ interface were built as described in the [native interface record](svzerod-native-interface-plan.md). Its source archive SHA-256 is `0fc612fa7bbf299876dd79fa900490e03ddf40aa973b12d4e5acae88941a5330`. The native CLI was compiled from the archive's unmodified `applications/svzerodsolver.cpp` (SHA-256 `1fc2e5567db6de4a424f663f89c6b2c74ebe1f9a2c6f970a96e6fd5b308271db`) and linked to that interface library with `$ORIGIN` as its runtime library path. For an already-built interface library, source tree and matching Eigen 3.4.0 and nlohmann/json include directories, the equivalent Linux command is:

```sh
c++ -std=c++17 -O2 \
  -I"$SV_SRC/src/algebra" -I"$SV_SRC/src/model" -I"$SV_SRC/src/solve" \
  -I"$EIGEN_INCLUDE" -I"$JSON_INCLUDE" "$SV_SRC/applications/svzerodsolver.cpp" \
  -L"$SV_BUILD/build" -lsvzero_interface -Wl,-rpath,'$ORIGIN' \
  -o "$SV_BUILD/build/svzerodsolver"
```

Use trusted, verified inputs and keep `libsvzero_interface.so` beside the executable. The build and library are platform-dependent. This command does not verify the entire dependency tree or establish supply-chain trust.

## Observed result and remaining work

The native executable and Rust runner completed the included 30-cycle, 689-points-per-cycle synthetic case. The result contains 48 fields and 20,641 samples per field; the CSV SHA-256 was `7d3516c660e32bc4a843cd5105b981c59bdfd49b0f187a981544afa053c3252d`. It matched the earlier independently distributed svZeroDSolver v3.2 Python-wheel output byte for byte for that input. A separate numeric check matched all 990,768 values in the plot data against the CSV; it did not visually verify rendering. The baseline and 10%-changed resistance example were also compared across all 990,768 paired values, with a separate calculation matching the reported difference metrics and embedded plot values. The upstream source executable and wheel share the svZeroDSolver implementation, so this is a regression check, not independent physiological validation. An invalid synthetic model produced a failure receipt. The earlier [Heart vs svZeroDSolver 30-cycle comparison](svzerod-four-chamber-30-cycle-plan.md) still fails its declared 2% endpoint gate.

Still needed: visual verification of the plot, a convenient case editor, verified physical units and parameter provenance; independent patient measurements and calibration; broader solver/model verification; secure patient-data lifecycle; integration with imaging, 1D/3D, mechanics and electrical activation; and clinical validation for each intended use. `hemo-sim` does not yet provide these. A full system and validated medical application remain open.

For later 3D work, [svMultiPhysics documents a direct svZeroDSolver interface](https://simvascular.github.io/documentation/multi_physics.html). That existing coupling is a candidate to evaluate before implementing another solver; it has not been run or validated through this feature.
