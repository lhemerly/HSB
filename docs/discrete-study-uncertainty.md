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

REST and MCP callers can analyze an owner-scoped published study with
`POST /v1/twins/{id}/study/uncertainty` or
`analyze_sensitivity_study_uncertainty`. Supply `study_id`, `probabilities`
(the MCP tool also needs `twin_id`), and optional `offset` and `limit` (1–100).
For example, the REST JSON body is:

```json
{"study_id":"00000000-0000-0000-0000-000000000000","probabilities":[{"name":"low","probability":0.2},{"name":"middle","probability":0.5},{"name":"high","probability":0.3}],"offset":0,"limit":50}
```

Use the actual published study ID and names. Each request supplies the whole
distribution; pages include its normalized probabilities and up to 100 terminal
results. The analysis is computed on demand and does not persist weights or
retry retention. It is unavailable after the in-memory result is released or
the session expires or restarts. Existing input, output and work limits apply.

The probabilities and their scientific justification are the caller's
responsibility. The output describes only the supplied finite scenarios and
does not estimate uncertainty between them, model-form or anatomical error,
numerical discretization error, or patient-specific clinical uncertainty. It
is not retained by the hosts. See [matched scenarios](repair-comparisons.md#matched-assumption-scenarios).
