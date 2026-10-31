# Beeler–Reuter 1977 single-cell comparison protocol

This protocol develops an experimental mammalian ventricular cell model, not a
human patient model or medical device. It compares independently evaluated
implementations of the published model, a numerical verification step rather
than biological or clinical validation. The reference is the Physiome Model
Repository's CellML-generated Python equations for its Beeler–Reuter exposure,
changeset `cb090c96a2ce`, available at
[the generated-code page](https://models.physiomeproject.org/e/c1/beeler_reuter_1977.cellml/%40%40cellml_codegen/Python).
The original model is [Beeler and Reuter (1977)](https://doi.org/10.1113/jphysiol.1977.sp011853).

Before observing results: use the CellML exposure's default eight initial
states and constants. Apply zero external current through 10 ms, then a
constant inward stimulus of 0.5 µA/mm² for 1 ms, then zero through 300 ms;
split the integrations exactly at the stimulus edges. Compare all eight state
variables at 0, 10, 11, 20, 50, 100, 200 and 300 ms. Independently calculate
reference trajectories using the generated Python derivative with classic
RK4 at 0.005 and 0.0025 ms. The references must agree at every sample within
0.005 mV for voltage, 1e-5 for each dimensionless gate, and 1e-8 in the
reference's calcium concentration units. If they do not, the comparison has
no accepted reference.

Use Heart's explicit Euler implementation at 0.001 ms and compare it to the
0.0025 ms RK4 reference at each sample. The predeclared bounds are 0.1 mV for
voltage, 0.001 for each gate, and 1e-6 calcium concentration units. Also
compare the independently evaluated derivatives at the initial state and at
selected finite valid states within relative/absolute floating-point tolerance;
separately test removable singularities at -47 mV and -23 mV, invalid states,
and transactional failure. Do not relax bounds after seeing output; retain
any failure and investigate it separately.

The source model uses milliseconds, millivolts, µA/mm², µF/mm², mS/mm² and
its stated calcium concentration units. The test uses those units directly;
no physiological tissue conductivity, human calibration, tissue propagation,
patient data, or clinical safety is inferred. Explicit Euler requires a
caller-chosen and checked time step and may reject unstable states. This
protocol concerns the isolated cell. A later [tissue integration](beeler-reuter-tissue-plan.md)
has separate synthetic verification; independent cardiac-suite and patient
comparisons remain open.

## First result and predeclared follow-up

The initial Euler comparison **failed**: at 0.001 ms its maximum sampled
voltage error against the refined generated reference was `0.111792377878 mV`,
above the original `0.1 mV` limit. The remaining seven state errors were
within their original bounds. The generated-reference RK4 step comparison
passed. Rate probes, removable-singularity checks and invalid-input tests also
passed. The original result is retained; it is not relabeled as a pass.

Before running the follow-up, repeat the same protocol and reference with an
Euler step of 0.0005 ms. Require each of the eight maximum sampled errors to
be strictly less than 60% of the corresponding 0.001 ms error, and require
the same absolute bounds originally declared above. This is a distinct
refinement check and does not change the first test's failed acceptance. It
also does not establish that either step is sufficient for other stimuli,
parameter changes, tissue propagation or clinical use.

## Follow-up result and reproduction

The half-step follow-up passed on Rust 1.95.0 and 1.88.0. The maximum sampled
voltage error was `0.0558380821954 mV`; each of the eight errors was below
60% of its 0.001 ms counterpart and below its original absolute limit. The
largest RK4 reference-step difference at the declared sample times was
`2.0711e-6 mV` for voltage and `1.6253e-7` for a gate, both within the
predeclared reference limits. The complete [reference values](evidence/beeler-reuter-reference.json)
and [comparison receipt](evidence/beeler-reuter-comparison.json) preserve
provenance, source hashes and the first failed result.

The reference is the generated CellML derivative integrated by a separate
Python RK4 driver; it is not a measurement or an external solver run. The
page returned HTTP 403 through the tool's direct fetch during this work, but
its search-cache rendering supplied the code. We extracted only `initConsts`
and `computeRates` into a private validation file; the extraction's SHA-256 is
`c9fc4b69ccddf497c77fd3f0da50afc513a39d21da8f036a2b257fc108c45c9e`.
The third-party source code is not included in this repository. To reproduce,
save the generated-code page as text or HTML when accessible, then run:

```sh
python3 scripts/extract_br77_reference.py saved-physiome-page.txt /tmp/br77-generated.py
python3 scripts/br77_reference.py /tmp/br77-generated.py > /tmp/br77-reference.json
python3 scripts/br77_fixture.py /tmp/br77-reference.json /tmp/br77-fixtures
cargo test -p hemo-electrophysiology --test beeler_reuter --locked -- --nocapture
```

The first command checks the extracted reference against the pinned hash;
changes in upstream formatting or code are rejected and require provenance
review. The Python reference uses NumPy to import the generated module and
uses equivalent scalar operations for the selected trajectory. The final
command uses the checked-in numeric fixtures; compare newly generated fixture
bytes with those in `crates/hemo-electrophysiology/tests/data/` to confirm a
fresh generation. The checked-in fixtures are numerical observations, not
third-party code. The explicit-Euler time step remains the caller's
responsibility, and the 0.0005 ms result applies only to this test protocol.
