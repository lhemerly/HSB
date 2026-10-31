# Open 1D vessel and external RCR: full-pulse refinement plan

This is a synthetic numerical study of the [fixed-schedule pulse](svzerod-multiport-pulse-plan.md), not a clinical or published-case validation. Record failures and incomplete runs; do not retune the following gates after seeing the results.

Use the same 0.1 m vessel, inlet, RCR, initialization, 0.8 s duration, 51 external output points per coupling window, and coupling limits as the preceding fixed-schedule run. For temporal refinement use 20 vessel cells and 800, 1600 and 3200 coupling windows, each with four fixed 1D subwindows. For spatial refinement use 20, 40 and 80 cells, 1600 windows and respectively 2, 4 and 8 fixed 1D subwindows; this halves the 1D step as the cell size halves while keeping the coupling interval fixed. The 20-cell/1600-window temporal and spatial controls have different 1D schedules and must both be run. Require each fixed subwindow to take exactly one accepted stable 1D step. This spatial arm changes both 1D mesh and 1D time step; it is a combined refinement and cannot alone isolate spatial error.

For each run independently audit every window's RCR capacitor update, endpoint and integrated exchange, port and network balance, cumulative combined volume, analytic inlet integral, time and work limits using the original bounds. At common physical times every 0.01 s, compare outlet flow, capacitor pressure, and vessel stored volume. Normalize maximum absolute differences by fixed scales of `8e-5 m³/s`, `10000 Pa`, and `1e-5 m³` respectively. For each quantity in each arm, require the fine-to-medium difference to be smaller than the medium-to-coarse difference and below respectively `0.02`, `0.01`, and `0.01` on those scales. The study gates are indicators, not an estimate of the true error or an asymptotic order. Save all traces and failed runs; time out each run at 600 s. The coupling interface and 0D time discretization change with temporal refinement; the spatial arm holds the external 0D substep size fixed.

## Observed result

All six runs completed the full cycle, and all twelve independent per-run audit checks passed. The largest absolute combined-volume residual was `1.60e-12 m³`, below the `1e-11 m³` bound. The following entries are the maximum differences over the 80 common times divided by the fixed scales above:

| Arm | Quantity | Coarse–medium | Medium–fine | Fine limit |
| --- | --- | ---: | ---: | ---: |
| Time | Outlet flow | 0.0005852 | 0.0003100 | 0.02 |
| Time | Capacitor pressure | 0.00001320 | 0.000006971 | 0.01 |
| Time | Vessel volume | 0.00002072 | 0.00001093 | 0.01 |
| Combined mesh and 1D time | Outlet flow | 0.005309 | 0.003006 | 0.02 |
| Combined mesh and 1D time | Capacitor pressure | 0.00008446 | 0.00003522 | 0.01 |
| Combined mesh and 1D time | Vessel volume | 0.0001281 | 0.00005322 | 0.01 |

All six declared comparison gates pass. They measure differences between numerical solutions on one synthetic waveform, not error against an exact 1D solution. The study does not prove an order of convergence, isolate mesh effects from the refined 1D time step, check all interior fields, establish periodicity, or validate a patient simulation. The outlet exchange tolerance remained `1e-14 m³` per window; finer runs accumulate more windows, so the independent cumulative balance matters. Raw traces, source snapshots by hash, per-run checks and toolchain information are pinned in the [receipt](evidence/svzerod-open-refinement.json).

To reproduce after building the pinned worker and library as described in the [transaction plan](svzerod-rcr-transaction-plan.md), set `HEART_SVZERO_WORKER` and `HEART_SVZERO_LIBRARY` to their absolute paths. In a new empty directory designated by `OUT`, run:

```sh
for run in t800 t1600 t3200 x20 x40 x80; do
  HEART_PULSE_REFINEMENT="$run" timeout 600 cargo test -p hemo-coupling --features external-svzerod --test external_svzerod_rcr --locked -- --ignored real_native_solver_open_pulse_refinement --nocapture > "$OUT/svzerod-open-refinement-$run-v1.log" 2>&1 || exit 1
done
python3 scripts/audit_svzerod_open_refinement.py "$OUT" "$OUT/report.json"
python3 scripts/test_audit_svzerod_open_refinement.py "$OUT"
```

The comparison audit also reruns the per-window decimal audit on each trace and verifies each shared sample against its corresponding accepted window. The `OUT` variable must name an existing, empty directory; the report is created exclusively to avoid overwriting evidence.
