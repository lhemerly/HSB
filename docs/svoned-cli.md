# Run a 1D vascular network with svOneDSolver

`hemo-sim run-1d` runs a trusted, locally installed [SimVascular svOneDSolver](https://github.com/SimVascular/svOneDSolver). This is a one-dimensional vascular model for research, not a 3D solver, a complete heart model, or a validated clinical tool. It requires Linux, `prlimit`, a compatible native solver and its runtime libraries. The wrapper is Rust; svOneDSolver is a separate upstream executable.

The checked-in tube and bifurcation examples are from svOneDSolver commit `8939eed9f21820f3caa551fa22a9eb8b4972a1a8`; their upstream license is in `examples/svoned/LICENSE-svOneDSolver.txt`. For example, after building `hemo-sim` and svOneDSolver:

```sh
cargo build --release -p hemo-sim --locked
target/release/hemo-sim run-1d \
  --solver /path/to/OneDSolver \
  --case examples/svoned/tube_rcr.in \
  --output /tmp/tube-run \
  --units unverified --provenance 'upstream tube example'
```

The output directory must not already exist. It contains the input snapshot, solver log, original solver outputs, `results.csv`, `summary.json`, and `execution.json`. The CSV has `segment,node_index,saved_index,pressure,flow,area`; original solver output columns have no timestamps, so `saved_index` is an index, not an asserted time. The first column is the initial state. Units are deliberately marked unverified: no unit conversion, physiological calibration or parameter checking is performed. The input step size and save interval are recorded as supplied, without establishing their units.

The runner accepts a bounded subset of legacy text cases: `MODEL`, `NODE`, `SEGMENT`, `JOINT`, `JOINTINLET`, `JOINTOUTLET`, inline `DATATABLE ... LIST`, `SOLVEROPTIONS`, `MATERIAL`, and `OUTPUT TEXT`. It restricts model and segment identifiers, element counts, output intervals and total output rows. External data tables and other output formats are not supported. Admission is not a complete semantic or physiological input validator. A passed run means that the process exited successfully and the expected pressure, flow, and positive area arrays have consistent dimensions and finite values; it does not establish convergence or clinical accuracy. Inspect the log as well.

Only use trusted executables and trusted cases. The subprocess runs with the caller's privileges in a private output directory with bounded CPU time, wall time, address space and file size. These resource limits are not a security sandbox. The receipt records hashes of the executable and input, but does not identify or hash dynamically loaded libraries. Avoid placing identifiable patient data in examples or public repositories.

## Reproduction evidence and limitations

On the locally built, unmodified executable at the pinned upstream commit, the included tube case produced 51 nodes and two saved columns. Its three raw field files matched the previously recorded upstream run byte for byte. Independently checking the normalized CSV against all raw values passed; inlet and outlet pressure, flow and outlet area passed the analytic checks described in [the tube comparison](svoned-rcr-steady-comparison-plan.md).

The included bifurcation case produced three segments, 11 nodes per segment and 201 saved columns. The existing [bifurcation audit](svoned-bifurcation-rcr-plan.md) passed its 13 upstream-derived assertions and its additional checks on this run. This repeats a documented synthetic benchmark; it is not a full reproduction of the referenced paper or independent patient validation. Broader model coverage, verified physical units and boundary conditions, image-to-network integration, patient-specific validation, visualization of these 1D results, and clinical verification remain open.
