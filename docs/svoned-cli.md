# Run a 1D vascular network with svOneDSolver

`hemo-sim run-1d` runs a trusted, locally installed [SimVascular svOneDSolver](https://github.com/SimVascular/svOneDSolver). This is a one-dimensional vascular model for research, not a 3D solver, a complete heart model, or a validated clinical tool. It requires Linux, `prlimit`, a compatible native solver and its runtime libraries. The wrapper is Rust; svOneDSolver is a separate upstream executable.

The checked-in tube and bifurcation examples are from svOneDSolver commit `8939eed9f21820f3caa551fa22a9eb8b4972a1a8`; their upstream license is in `examples/svoned/LICENSE-svOneDSolver.txt`. `tube_rcr_tolerance_1e-6.in` modifies the tube input by relaxing the Newton tolerance from `1e-8` to `1e-6`; it is not the unmodified upstream test. For example, after building `hemo-sim` and svOneDSolver:

```sh
cargo build --release -p hemo-sim --locked
target/release/hemo-sim run-1d \
  --solver /path/to/OneDSolver \
  --case examples/svoned/tube_rcr_tolerance_1e-6.in \
  --output /tmp/tube-run \
  --units unverified --provenance 'modified synthetic tube example'
```

The output directory must not already exist. It contains the input snapshot, solver log, original solver outputs, `results.csv`, `plot.html`, `summary.json`, and `execution.json`. The CSV has `segment,node_index,saved_index,pressure,flow,area`; original solver output columns have no timestamps, so `saved_index` is an index, not an asserted time. The first column is the initial state. The offline plot offers pressure, flow and area at each segment's first and last node; every admitted node remains in the CSV. Its horizontal axis is explicitly the saved index. The plot's hash is recorded in the summary and receipt. Embedded values have been checked against CSV output; visual browser interaction remains unverified. Units are deliberately marked unverified: no unit conversion, physiological calibration or parameter checking is performed. The input step size and save interval are recorded as supplied, without establishing their units.

The runner accepts a bounded subset of legacy text cases: `MODEL`, `NODE`, `SEGMENT`, `JOINT`, `JOINTINLET`, `JOINTOUTLET`, inline `DATATABLE ... LIST`, `SOLVEROPTIONS`, `MATERIAL`, and `OUTPUT TEXT`. It restricts model and segment identifiers, element counts, output intervals and total output rows. External data tables and other output formats are not supported. Admission is not a complete semantic or physiological input validator. A passed run means that the process exited successfully, no line beginning with `Error:` was found in the bounded solver log, and the expected pressure, flow, and positive area arrays have consistent dimensions and finite values; it does not establish convergence or clinical accuracy. Inspect the log as well: other warnings or error formats may not be detected. svOneDSolver can report Newton failure yet exit zero, so a successful exit alone is not enough.

Only use trusted executables and trusted cases. The subprocess runs with the caller's privileges in a private output directory with bounded CPU time, wall time, address space and file size. These resource limits are not a security sandbox. The receipt records hashes of the executable and input, but does not identify or hash dynamically loaded libraries. Avoid placing identifiable patient data in examples or public repositories.

## Reproduction evidence and limitations

The earlier wrapper incorrectly reported the unmodified upstream tube run as passed: its log contains **27 `Error: Newton not converged` messages**, despite a zero exit status and endpoint values that met the upstream numerical checks. The current runner rejects this run. The earlier endpoint and profile comparisons remain numerical observations, not convergence-qualified validation; see the correction in [the tube comparison](svoned-rcr-steady-comparison-plan.md). Older preview packages do not include this error check and should be replaced.

A modified tube input with Newton tolerance `1e-6` completed without error or warning lines on this machine. This is a changed solver setting, not an exact reproduction of the upstream input, and does not establish convergence under refinement. The included unmodified bifurcation case produced three segments, 11 nodes per segment and 201 saved columns. The existing [bifurcation audit](svoned-bifurcation-rcr-plan.md) passed its 13 upstream-derived assertions and its additional checks. This repeats a documented synthetic benchmark; it is not a full reproduction of the referenced paper or independent patient validation. Broader model coverage, verified physical units and boundary conditions, patient-specific validation, visualization of these 1D results, and clinical verification remain open.

The [preparation workflow](dicom-to-svoned.md) maps measured sections into an equivalent vessel or a serial section network. A [1D observation comparison](svoned-observations.md) compares one node with supplied data using an explicitly inferred time grid. A [separate inlet command](svoned-inlet.md) can place an explicitly transformed periodic flow waveform into a case. An [outlet command](svoned-outlet.md) applies explicitly supplied RCR parameters to one branch. The [circulation workbench](circulation-workbench.md) runs the bundled bifurcation alongside separate four-chamber experiments and reports.
