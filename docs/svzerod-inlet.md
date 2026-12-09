# Supply a periodic 0D inlet waveform

`hemo-sim prepare-0d-inlet` replaces one explicitly named, unshared `FLOW` inlet in an svZeroDSolver case with a supplied `time,value` CSV. It creates a new case and a provenance record; the original case is unchanged. This is a research input feature, not a determination that the flow belongs to a particular patient or anatomy.

The configuration declares `boundary_name`, `periodicity: repeat`, unit labels, provenance and four numerical transforms:

```text
case time = data time × time_case_units_per_data_unit + time_offset_case_units
case flow = data value × flow_case_units_per_data_unit + flow_offset_case_units
```

The time scale must be positive; flow scale must be nonzero. The transformed waveform must be finite, have strictly increasing times, begin exactly at zero, and end at exactly the source boundary's existing positive period. The first and last converted flow values must agree within the caller's nonnegative endpoint tolerance. A nonzero permitted mismatch remains a cycle-boundary discontinuity. The command does not smooth or resample data or propagate measurement uncertainty. This conservative path requires a uniquely named `FLOW` boundary referenced by exactly one vessel inlet, not a shared inlet/outlet, and a source boundary containing only `t` and `Q` arrays. Other parts of the source case are retained. The caller must establish the time alignment, sign convention, measurement location and conversion factors; the solver case units remain unverified.

```sh
./target/release/hemo-sim prepare-0d-inlet \
  --case /private/path/prepared/case.json --data /private/path/flow.csv \
  --config /private/path/inlet-setup.json --output /private/path/new-inlet
```

See [the synthetic setup](../examples/svzerod/inlet-0d.json). The new owner-only directory contains `source-case.json`, `waveform.csv`, `config.json`, `case.json`, and the last-written `inlet-preparation.json` with hashes and assertions. Its `first_flow_case_units` and `arithmetic_sample_mean_flow_case_units` are diagnostics; the latter is a mean of samples, not a time-weighted mean. Hashes do not authenticate the source. Input and output can contain sensitive data and are not de-identified; this preview is not an approved identifiable-patient-data workflow.

An optional v2 setup may explicitly set `solver_rho_infty` between 0 and 1; see [the endpoint example](../examples/svzerod/inlet-0d-endpoint.json). This writes `simulation_parameters.rho_infty` in the prepared case and records both the prior and selected values. It changes the generalized-alpha integrator, not just its output format. The v1 setup never changes that setting. For pinned svZeroDSolver v3.2, `rho_infty=0` evaluates constraints at the step endpoint. It does not change the initial state and does not establish accuracy for other models. Choose it only deliberately and check temporal refinement. The [synthetic control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/flow-endpoint-control-plan.md) passed the positive-time flow check at 200 intervals but failed its pressure holdout; [400- and 800-interval controls](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/flow-endpoint-refinement-plan.md) passed those informed synthetic checks and showed decreasing final-cycle pressure error.

To use the inlet in fitting, pass its directory with `--inlet` alongside the **original source** specified by `--case`, or alongside the geometry-prepared input and segmentation described in [the linked imaging guide](imaging-to-multifield-fit.md). The fitter replays the inlet conversion, checks that its source case matches that original, and retains input snapshots in `inlet-provenance`. The fit receipt reports if the search changes inlet values and whether any observation file is byte-identical to the inlet CSV. Byte inequality does not establish measurement independence: transformed, resampled or related observations can still reuse the same data.

The pinned svZeroDSolver's default steady initializer can begin with a flow different from the waveform's first sample; its endpoint output can show a transient mismatch as the new boundary is imposed. The command does not replace the solver's initialization or promise exact first-cycle flow. In the [synthetic end-to-end test](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/labelmap-flow-to-fit-plan.md), the waveform begins at 10 and has arithmetic sample mean 11; the solver reported approximately 11 at time zero and its maximum positive-time error was 0.5. That **failed** the predeclared 0.1 flow bound, even though later synthetic pressure comparisons passed. Review initialization and first-cycle behavior for every case; excluding startup is not a substitute for validation.
