# Discrete uncertainty for matched repair studies

Native callers can analyze a completed `ComparisonStudyResult` with
`hemo_twin_state::uncertainty::analyze_discrete_study`. Provide one probability
for every exact scenario name; the order need not match. Probabilities must be
finite, nonnegative, and sum to one within `1e-12`. The returned probabilities
are normalized by that sum and listed in scenario order. Zero-weight scenarios
are allowed.

```rust,ignore
use hemo_twin_state::uncertainty::{analyze_discrete_study, ScenarioProbability};

// `study` is a completed, matched ComparisonStudyResult with these names.
let weights = [
    ScenarioProbability { name: "low".into(), probability: 0.2 },
    ScenarioProbability { name: "middle".into(), probability: 0.5 },
    ScenarioProbability { name: "high".into(), probability: 0.3 },
];
let uncertainty = analyze_discrete_study(&study, &weights)?;
```

For each matched terminal the result contains the probability-weighted mean,
population standard deviation, 5%, 50% and 95% inverse-CDF quantiles, and the
probability that the candidate-minus-baseline change is strictly positive.
Pressure is in Pa and outward flow in m³/s. Quantiles select the first value
whose cumulative probability reaches the requested level; they do not
interpolate between scenarios. This is a discrete distribution, not a
confidence interval. The analysis checks scenario names, shared source and
candidate identities, sample grids, terminal identities, and finite changes;
it neither reruns simulations nor authenticates a modified in-memory result.

The probabilities and their scientific justification are the caller's
responsibility. The output describes only the supplied finite scenarios and
does not estimate uncertainty between them, model-form or anatomical error,
numerical discretization error, or patient-specific clinical uncertainty. It
is currently a native library operation and is not retained or exposed through
REST or MCP. See [matched scenarios](repair-comparisons.md#matched-assumption-scenarios).
