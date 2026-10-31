# Prescribed-inlet 1D vessel and external RCR: synthetic pulse

The earlier [single-port experiment](svzerod-rcr-transaction-plan.md) used a
closed upstream end, so its total external network volume was also the RCR
exchange. This follow-up uses accepted-stage per-node network volumes to
separate a prescribed inlet from the external RCR outlet. The new port ledger
is an in-memory diagnostic; checkpoint deserialization does not invent it.

Before the run, use the same 0.1 m, 20-cell vessel and RCR parameters as the
single-port experiment, with two External nodes: a prescribed inlet at node 0
and the external RCR at node 1. The initial vessel and capacitor pressure are
`10000` Pa and all initial flow is zero. Prescribe
`Q_in(t) = 8e-5 sin²(pi t / 0.8)` m³/s for one 0.8 s synthetic period. Run
800 windows of 0.001 s with 50 external samples per window. At each window
use at most 32 coupling iterations, relaxation 0.5, endpoint flow tolerance
`2e-9` m³/s, outlet exchange-volume tolerance `1e-14` m³, network balance
tolerance `1e-13` m³, and at most 100 network steps and 200 attempts per
trial. Use a 600 s overall limit and retain partial trace and failures.

Require each accepted window to pass those gates, report the inlet and outlet
port volumes separately, and verify that their sum matches the original
aggregate ledger within `1e-16` m³ per window. Compare total inlet volume
with the waveform's analytic integral `3.2e-5` m³ within `1e-10` m³. An
independent decimal audit must recompute each RCR capacitor endpoint from its
linear flow waveform, the per-port and network volume balances, and the
combined vessel/capacitor/distal balance. Require the cumulative combined
balance residual below `1e-11` m³ and each capacitor pressure within `1e-5`
of `max(1 Pa, abs(exact pressure))`. Record incomplete runs without loosening
limits. The prescribed waveform and parameters are synthetic SI inputs, not
patient calibration or a clinical benchmark. One fixed mesh and time step do
not establish convergence, periodic steady state, a closed circulation or
3D FSI accuracy.

## Linear-flow result and midpoint follow-up protocol

The original run failed on window 22 after 21 accepted windows. An
instrumented repeat reproduced the failure: at iteration 32 the exchange
volume error was `6.02e-22` m³, but the endpoint flow error was `2.73e-9`
m³/s against `2e-9`. The original partial trace and source snapshot are
retained; the 800-window result is not available. This observation suggests
that a single linear outlet-flow profile has insufficient freedom to satisfy
both discrete constraints at this time step; it does not prove a general
convergence limit.

Before running the follow-up, retain the same geometry, waveform, 800 windows,
duration, iteration budget and numerical gates. Replace the one-segment RCR
flow with a continuous two-segment linear profile, with an independently
iterated midpoint and endpoint. Its integral is `dt*(q0+2*qmid+q1)/4`.
Use 51 external samples so the midpoint lies exactly on a native substep.
Compare the reported RCR capacitor pressure with a separately evaluated exact
piecewise-linear RCR solution on both half-windows. As before, independently
audit per-port and cumulative volume, inlet integral, and every acceptance
gate. Keep the linear-profile failure separate and record any follow-up
failure rather than changing bounds. Pressure is still interpolated linearly
at the 1D boundary, so a passing result does not establish equality of the
full interface waveforms, temporal or spatial convergence, or clinical use.

## Midpoint result and fixed-schedule follow-up

The midpoint run accepted 567 windows but failed on window 568. At iteration
32 its exchange-volume error was `-2.03e-12` m³ and endpoint-flow error was
`1.35e-8` m³/s, both outside the declared limits. An instrumented repeat
showed a repeating iteration pattern: the 1D solver alternated between three
and four accepted adaptive substeps as the pressure guess changed. This is a
case-specific observation, not proof that all fixed-point failures share the
same cause. Both partial runs and their source snapshots are retained.

For the next informed follow-up, keep the midpoint profile, 51 external
samples, 800 windows, the original limits and all acceptance gates. Divide
each coupling window into four equal 1D subwindows, each required to complete
in exactly one accepted 1D step; reject a trial if that condition is not met.
The 100-step and 200-attempt limits apply to the entire window, not each
subwindow. This removes adaptive substep-count changes within a coupling
trial when the fixed schedule is stable. Preserve failure if the schedule is
not stable or the coupling does not meet the unchanged limits. Independently
audit the resulting per-window RCR, interface and cumulative volume checks;
the fixed schedule is not a spatial or temporal convergence study.

## Fixed-schedule result

The fixed-schedule midpoint run completed all 800 windows and met the
declared per-window gates. Its inlet volume was `3.2000000000000005e-5` m³,
the largest outlet exchange mismatch was `9.997e-15` m³, and the largest
endpoint-flow mismatch was `7.51e-11` m³/s. An independent decimal audit
recomputed the piecewise-linear RCR solution, port and network ledgers and
cumulative combined balance: the maximum RCR capacitor-pressure error was
`9.70e-10` on the declared scale and cumulative balance residual was
`-6.50e-13` m³. A repeat produced the same 800 window records. The final
capacitor pressure was `4331.48` Pa, down from `10000` Pa initially; no
periodic steady state is claimed.

The audit's first attempt failed an additional reported-residual consistency
check because subtracting shortest decimal representations differs slightly
from the stored binary64 subtraction. Recomputing that reported subtraction
in binary64 resolved the check; the independent decimal physical gates and
their bounds were unchanged. Both audit reports and the original linear and
adaptive-midpoint failures are retained and pinned in the
[receipt](evidence/svzerod-multiport-pulse.json). The audit checks the reported
port volumes against the recorded network storage and analytic RCR dynamics;
it does not independently reassemble the full 1D fields or prove spatial or
temporal convergence.

The opt-in `external_svzerod_network::advance_with_midpoint_fixed` API accepts
one external RCR and caller-supplied boundaries at other External nodes. The
boundary callback must be deterministic and side-effect free because it is
replayed across coupling iterations. `FixedSchedule` bounds the aggregate 1D
steps and attempts across all subwindows. Cancellation, an unstable fixed
subwindow, exhausted work and observer failure leave the published network
unchanged; the external trial is rejected when its worker remains responsive.
If a commit acknowledgement is lost, the worker is discarded and its outcome
is unknown. The optional observer reports tentative iterations; its own side
effects cannot be rolled back. The separate native process is not a security
sandbox, and this interface is not approved for patient data.

To reproduce, build the native worker and library as described in the
[transaction report](svzerod-rcr-transaction-plan.md), set
`HEART_SVZERO_WORKER` and `HEART_SVZERO_LIBRARY` to their absolute paths, then
run and retain the ignored test's log, then audit it:

```sh
cargo test -p hemo-coupling --features external-svzerod --test external_svzerod_rcr --locked -- --ignored real_native_solver_fixed_midpoint_synthetic_pulse --nocapture > /tmp/heart-multiport-pulse.log 2>&1
python3 scripts/audit_svzerod_multiport_pulse.py /tmp/heart-multiport-pulse.log /tmp/heart-multiport-pulse-audit.json
python3 scripts/test_audit_svzerod_multiport_pulse.py /tmp/heart-multiport-pulse.log
```

The raw synthetic traces and failed attempts are retained outside the checkout
under `validation/svzerod-multiport-*`. This is an open RCR on one fixed 1D
mesh with a prescribed inlet, not a full heart, 3D FSI or medical validation.
