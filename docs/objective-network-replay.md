# Objective cycle 0D/1D replay

The synthetic objective cycle now records its initial vessel cells, tube and
boundary parameters, effective circuit step limit, and the accepted network
advance for every endpoint. The advance contains all accepted substep durations
when its existing 64-step trace bound is not exceeded. Its network work totals
also include rejected pressure probes; the accepted advance is reported
separately. The added observation fields do not change the solver or acceptance
checks.

`scripts/audit_objective_network_replay.py` independently reconstructs the
fixture's one-vessel, two-compartment discrete update from the recorded old
state, source waveform and substep durations. It solves the two subcritical
resistive boundary equations by bisection to floating-point precision, applies
the conservative MacCormack vessel update and the coupled Heun compartment
update, and compares each endpoint. It performs both single-interval checks
starting from recorded states and a cumulative replay from the initial state.
It also checks positivity, fluid CFL admissibility and the effective circuit
step limit. The fixture has no internal compartment links; the source waveform
is supplied by the recorded 3D interface exchange, whose reconstruction is
checked separately by `audit_objective_active_cycle.py`.

The 32-, 128- and 256-step cycles completed at a 5e-9 m/s objective transfer
bound and 1e-16 m FSI displacement tolerance. Each contained 256 accepted
network substeps. Across the 256-step cycle, maximum cumulative differences
from replay were 1.14e-16 m² in cell area, 1.69e-17 m³/s in cell flow and
4.72e-20 m³ in compartment volume. These differences include the effect of
using a tighter reference boundary solve than the solver's 1e-6 Pa stopping
criterion. Trace corruption checks confirm that the replay rejects the tested
area, flow, volume and substep-duration alterations. The 256-step physical
observations exactly match the previous run before the network fields were
added.

The audit uses recorded substep durations and the same discrete model, so it
is not an independent continuum solver or proof of physical convergence. It
does not establish unit provenance, anatomical fidelity, clinical validity or
resolution of the strict objective transfer failure. The [validation record](../../validation/objective-network-replay-v1/run.json)
contains the traces, source snapshots, audits and corruption checks.

A subsequent [vessel refinement experiment](objective-network-continuum.md)
compares the discrete network with a separately discretized, qualified
linearized continuum reference and records the limits of that comparison.

The replay also supports the fixture's minmod and monotonized-central vessel
schemes. Their bounded comparison is described in
[objective cycle vessel schemes](objective-network-schemes.md).
