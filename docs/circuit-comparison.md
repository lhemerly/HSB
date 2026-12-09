# Prescribed closed-circuit comparisons

`hemo_solver_0d::comparison::compare` runs explicitly specified baseline and
candidate circuits across caller-supplied scenarios. Each candidate starts
from its scenario's same initial volumes and changes one declared connection:
either increasing both forward and reverse resistance or closing the link.
The baseline and other candidates are independent. Scenarios may deliberately
use different physiological parameters, but must have the same ordered graph
topology so connection indices retain their meaning.

The request specifies the period, settling cycles, phase sampling, integrator
settings and numerical limits. The returned in-memory report retains a clone
of that request and each successful or numerically rejected raw trajectory.
Connection means are signed, calculated from integrated transfers over the
final cycle, and use the baseline connection order; a closed connection has
zero mean flow. Pressure minima and maxima are **sampled** values using each
compartment's specified pressure law and reference. They are not necessarily
continuous-time extrema. Final volumes are in m³, mean flows in m³/s and
pressures in Pa.

Each run is marked `PassedNumericalChecks`, `RejectedNumerically` with its
diagnostics and trace, or `Failed` with an error. The checks cover sampled
positive volumes, total-volume drift, last-two-cycle volume waveform agreement
and node-by-node transfer balance at every recorded interval. A
candidate-minus-baseline difference appears only if both runs pass. An invalid
candidate remains an explicit failure and does not alter the baseline or stop
other candidates. The request has bounds on run count, worst-case attempts and
retained trace size. These are numerical checks, not a determination that a
candidate is safe, beneficial, physiologically correct or in a validated domain.

An opt-in [directional mode](circuit-directional-comparison.md) also returns
separate forward and reverse transfers, with explicit additional work and
trace limits.

The fixed [verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-comparison-plan.md) replayed baseline,
fourfold shunt resistance and closure across three systemic-resistance scenarios.
All nine runs passed. Saved volumes and transfers matched the previously
archived synthetic cases within the declared tolerances; independently
reconstructed final-cycle flows, sampled pressure ranges and differences also
matched. A separate [archive audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-comparison-audit.json)
recomputed the periodicity, volume and node-balance checks directly from the
raw traces. The largest periodic volume difference was 8.72e-8 and the largest
node-balance residual used 0.102% of its interval tolerance. See the full
[results and source hashes](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-comparison.json).

The first attempt completed all nine numerical cases, then failed while
serializing a NumPy boolean in the audit report. That attempt remains in the
local `data/circuit-comparison-v1` directory. The corrected audit was run in a
new directory and passed without changing the numerical criteria. The complete
replay and audit took 3.12 s locally; its comparison process peaked at 35,676
KiB RSS. [Build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-comparison-build-checks.json) passed
tests, formatting and Clippy on Rust 1.88 and 1.99, plus a workspace check.

The Rust interface is illustrated by the fixed `synthetic_comparison` example.
A separate [local synthetic manifest and replay path](circuit-manifest.md)
now persists case inputs, solver settings, results, executable digest and basic
hardware metadata; it does not authenticate provenance. A bounded, authenticated
[stateless HTTP route](circuit-http.md) and [MCP tool](circuit-mcp.md) expose
the synthetic comparison. The replay uses previously observed synthetic
cases and is not independent physiological validation. It does not validate
tissue repair, resolve the 3D pressure failure or support clinical ranking.

Local bundles can also be analyzed with [paired scenario sensitivity](circuit-sensitivity.md).
It preserves failed runs and emits an envelope only when every requested
scenario has a passing baseline and candidate; it does not rank interventions.
