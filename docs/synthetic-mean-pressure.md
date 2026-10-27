# Sampled mean compartment pressure

The synthetic circuit sensitivity analysis now accepts `sampled_mean_pressure` for a selected compartment. It reconstructs pressure at the recorded final-cycle times using that scenario's pressure law and volume, and reports the time-weighted trapezoidal mean in pascals. Version-2 chamber-elastance and vascular-compliance actions use the candidate's changed law. The output includes the number of recorded samples; a failed numerical run yields an unavailable value, so an incomplete set of pairs cannot produce a scenario envelope.

This is the mean of a sampled model waveform over the declared final cycle, using the model's pressure datum. It is not a continuous-time quadrature error bound, a patient-specific pressure, or evidence of clinical significance. The selected compartment indices have meaning only in the supplied circuit topology. The same metric is available in the existing bounded, stateless HTTP and MCP sensitivity operations; their synthetic-only and retention limitations are unchanged.

For local bundle analysis, the [example selection](../examples/synthetic-circuit-mean-pressure.json) selects left ventricular, systemic vascular and right ventricular compartments in the existing synthetic case:

```sh
hemo-research sensitivity data/circuit-sensitivity-v2/bundle examples/synthetic-circuit-mean-pressure.json output.json
```

The [predeclared audit](synthetic-mean-pressure-plan.md) independently reconstructed 27 run/metric values and 18 paired differences from the previously saved trajectories and scenario laws. Its largest discrepancy was `1.82e-12 Pa`, within the fixed `1e-7 Pa` check. The [audit record](evidence/synthetic-mean-pressure-audit.json) binds the inputs, selected source files and executable by SHA-256, and the [analysis output](../data/synthetic-mean-pressure-v1/analysis.json) contains the per-scenario results. These were previously observed synthetic runs; the audit checks implementation arithmetic, not solver convergence or external physiology. The hashes do not establish authenticity or capture a complete build environment. An initial passing audit record is retained; the final rerun added the selected source hashes without changing the numerical checks.

On Rust 1.88, all 18 research sensitivity tests pass, including an analytically known mean for a linear vascular trajectory, changed chamber and vascular pressure laws, rejected runs, invalid pressure-reference selection and a malformed time grid. Strict research-package Clippy passes. The generated OpenAPI and MCP schemas include the new metric; focused adapter checks exercise both a passing HTTP case and a passing version-2 MCP action. The initial and final analysis outputs match apart from the executable hash after a type-signature cleanup. See the current checkpoint for the remaining 3D boundary, anatomical, validation and hosting work.
