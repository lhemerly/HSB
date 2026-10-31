# Experimental transactional svZeroDSolver RCR boundary

The [native-interface experiment](svzerod-native-interface-plan.md) showed
state-and-derivative replay for one external RCR fixture. Heart's 1D
`BoundaryDynamics` requires pure ODE stages and independently owned clones;
svZeroDSolver advances its own internal integrator, so it cannot safely be
substituted for that trait. This experiment provides a separate opt-in Rust
boundary API with explicit trial, commit and rejection semantics.

For the planned synthetic test, use a single external RCR with `Rp=8e6`,
`Rd=1.2e8` Pa s/m³, `C=1.5e-9` m³/Pa, distal pressure `500` Pa, initial
capacitor pressure `10000` Pa, initial inflow `1e-5` m³/s, and zero initial
flow derivative. Use two 0.005 s windows, 50 native samples per window, with
linear inflow ending at `2e-5` and `3e-5` m³/s. Before committing the first
window, evaluate and discard it, evaluate and reject a different inflow, and
evaluate the original again. Require exact repeated first-window endpoints,
unchanged committed state after rejection, and endpoint pressures within
`1e-5` of an independently calculated exact RCR solution normalized by
`max(1, abs(reference pressure))` for both committed windows. Reject invalid
inputs and wrong executable or library hashes; test malformed, oversized,
closed and timed-out worker responses without treating them as committed.

The worker process uses the previously built upstream library and a matching
C++ ABI; Rust communicates through a bounded text protocol rather than passing
C++ objects over FFI. It owns one generated RCR model and restores state,
derivative and flow parameters for every trial. The interface is experimental:
the worker is not a security sandbox, source hashes are caller-verified rather
than automatically authenticated, and no patient-data or multi-tenant
handling is provided. The boundary alone is not a closed circulation,
1D or 3D coupling, general rollback validation, or clinical evidence.

## Single-port 1D experiment

Before running the coupled test, connect that external RCR to one end of a
uniform 0.1 m Heart 1D vessel with 20 cells, reference area `1e-4` m²,
reference pressure `10000` Pa, wall stiffness `50000` Pa, density `1000`
kg/m³ and viscosity `0.004` Pa s. The other end is closed; the initial vessel
and RCR are at `10000` Pa with zero flow. Run two `1e-4` s windows. In each
fixed-point trial, use a linearly interpolated RCR pressure at the 1D port and
choose the RCR's linear terminal flow from the integrated 1D boundary volume.
Require signed exchange-volume mismatch below `1e-14` m³, endpoint flow
mismatch below `2e-9` m³/s, and the 1D network's own balance residual below
`1e-13` m³ before committing either state. Allow at most 32 iterations with
relaxation 0.5 and at most 100 1D steps and 200 attempts per trial.

Check that cancellation after an external trial and an intentionally
unconverged one-iteration attempt leave the original network and external
endpoint unchanged. For the two accepted windows compare the external RCR
capacitor pressure with the independent linear-inflow analytic solution
within `1e-5` of its magnitude and independently recompute a combined
vessel-plus-capacitor volume balance. These are chosen numerical gates on one
synthetic setup; neither this partitioned approximation nor its gates imply
1D spatial/time convergence, a closed circulation, 3D FSI or clinical
validity. If a commit acknowledgement is lost, the external worker is
discarded and its outcome is unknown; the 1D network is not published.

## Observed result and use

The real native worker passed the declared transaction checks: the discarded
first trial reproduced exactly, a different trial was rejected without changing
the committed endpoint, and both subsequent windows agreed with the analytic
RCR pressure within `4.00e-8` on the stated scale. A separate informed test
also passed with flow reversal and different window lengths. Malformed,
oversized, closed and timed-out fake workers, incorrect artifact hashes, lost
commit acknowledgement, invalid inputs and dropped trials exercised the error
paths. The worker uses one process per model and is terminated on drop or
protocol failure; its C++ standard-library calls stay within that process.

The synthetic 1D experiment completed both windows in nine coupling iterations
each. The largest signed exchange-volume mismatch was `5.09e-15` m³, the
largest endpoint flow mismatch was `1.02e-10` m³/s, and the independent
combined vessel/capacitor/distal balance residual was at most `5.09e-15` m³.
The independently recomputed capacitor-pressure differences were below
`1.04e-11` on the declared scale. Cancellation after a real external trial,
an intentionally unconverged one-iteration attempt, and a mismatched clock
left the published 1D and external states unchanged. A separate decimal audit
recomputed the time, exchange, pressure and volume checks from the saved
window trace; controlled mutations were rejected. The [receipt](evidence/svzerod-rcr-transaction.json)
records source, binaries, trace, checks and limitations.

### Temporal follow-up protocol

For the same 20-cell fixture and final time `0.0002` s, compare fresh runs of
2, 4 and 8 equal windows, using the same coupling tolerances and work bounds.
Before collecting these results, require every window to pass its exchange,
endpoint-flow and network-balance gates. At the common final time report the
maximum cell-area and cell-flow differences and the external capacitor-pressure
difference for adjacent grids. Normalize areas by the larger of `1e-4` m² and
the finest-grid peak area; normalize flows by the larger of `1e-8` m³/s and the
finest-grid peak flow; normalize capacitor pressure by the larger of 1 Pa and
its finest-grid magnitude. Require fine-adjacent differences below `1e-4` for
area, `0.05` for flow and `1e-3` for capacitor pressure, and require each
fine-adjacent difference to be smaller than its coarse-adjacent difference.
Record any failure without changing bounds. This is an informed temporal
diagnostic at one fixed spatial grid, not a spatial-convergence or clinical
validation.

### Temporal follow-up result

The first refinement attempt failed at the start of the eight-window run:
the external solver returned `-2.27e-20` m³/s for a requested zero flow,
slightly beyond the adapter's `1e-20` relative-only guard. A protocol trace
identified the value. The adapter now adds a floating-point allowance scaled
by pressure divided by proximal resistance; a controlled test accepts that
roundoff and still rejects a `1e-10` m³/s mismatch. The original failure log
and source snapshot are retained outside the checkout and pinned in the
receipt. This correction changes the endpoint guard, not the predeclared
refinement or coupling thresholds.

With that correction, all three runs passed their window gates. The normalized
coarse/fine adjacent differences were `3.25e-7` / `1.81e-7` for area,
`0.00920` / `0.00513` for flow, and `9.44e-10` / `3.00e-10` for capacitor
pressure. All declined and passed the declared bounds. A separate decimal
audit recomputed final-field differences from the saved cell arrays and
checked the reported per-window residuals; it did not independently rebuild
every 1D step. This informed, fixed-mesh, short-duration result does not
establish an asymptotic order, spatial convergence, or clinical validity.

Enable the Linux-only `external-svzerod` feature and use
`external_svzerod_rcr::ExternalRcr` for the external trial or
`external_svzerod_network::advance` for this single-port network exchange.
The caller supplies expected SHA-256 hashes for the executable and library;
those hashes prove file identity only, and the check is not a secure defense
against concurrent file replacement. Inputs and outputs are expressed in SI;
the caller remains responsible for choosing valid parameters and provenance.
The generated model is an open RCR with a prescribed distal pressure, not a
closed circulation. Each window assumes linearly varying 1D boundary pressure
and RCR inflow. Accepted flow and volume bounds do not establish spatial or
temporal convergence, equality of the full waveforms, or 3D FSI accuracy.
The original `advance` entry point requires one External node; the separate
`advance_with_boundaries` variants support other prescribed external nodes and
one external RCR. Cancellation is checked around
the native solve, not inside it; a lost acknowledgement poisons the worker
and leaves its external outcome unknown. A process boundary limits failure
propagation but is not a security sandbox or patient-data policy.

Build the upstream native library as described in the
[native-interface report](svzerod-native-interface-plan.md), then compile the
worker with a compatible C++ runtime and run the checks:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror crates/hemo-coupling/native/svzerod_rcr_worker.cpp -ldl -o /tmp/heart-svzerod-rcr-worker
cargo test -p hemo-coupling --features external-svzerod --test external_svzerod_rcr --locked
HEART_SVZERO_WORKER=/tmp/heart-svzerod-rcr-worker HEART_SVZERO_LIBRARY=/path/to/libsvzero_interface.so cargo test -p hemo-coupling --features external-svzerod --test external_svzerod_rcr --locked -- --ignored --nocapture
```

For the independent audit, run the last command with the test filter
`real_native_solver_couples_transactionally_to_1d_network` and retain its
output, then run:

```sh
python3 scripts/audit_svzerod_rcr_network.py /path/to/test.log /tmp/heart-svzerod-network-audit.json
python3 scripts/test_audit_svzerod_rcr_network.py /path/to/test.log
```

For the temporal check, retain output from the ignored test
`real_native_solver_network_temporal_refinement`, then run
`python3 scripts/audit_svzerod_rcr_refinement.py /path/to/refinement.log /tmp/heart-svzerod-refinement-audit.json`
and `python3 scripts/test_audit_svzerod_rcr_refinement.py /path/to/refinement.log`.
