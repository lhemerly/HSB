# Endpoint-evaluated inlet: finer-grid follow-up

The [200-interval endpoint-evaluation control](flow-endpoint-control-plan.md) satisfied the positive-time flow bound but failed the 0.2 standardized pressure holdout bound, with each score `0.257693`. Retain that failure. Before running this follow-up, repeat the same image-derived model, waveform, measured-data inputs, `rho_infty=0` selection and 25-candidate grid with 400 and 800 intervals per cycle, changing only the source case's output/time-step count. Preserve 200, 400 and 800 results and compare the selected 0D model against the independently integrated piecewise-linear RCR solution over its final cycle.

Require the same true parameter pair `(1000,1000)` to be the only candidate within the 0.01 score band on each finer grid; require combined standardized fitting and each disjoint-time pressure holdout score below 0.2; and require all positive-time inlet flow errors below `1e-5` source flow units. Independently recompute scores, source identities, explicit integrator setting and changed case fields. For the selected candidate, compare both pressure fields at every output time in the final cycle against the exact RCR solution, starting its capacitor at the steady sample-mean pressure. Require the maximum pressure error across the two fields to decrease from 200 to 400 to 800 intervals; report the initial flow error separately. This is an informed numerical follow-up on one synthetic case, not a general convergence or patient validation claim.

## Observed result

The 400- and 800-interval runs each selected `(1000,1000)` uniquely and passed their declared flow, fit and holdout checks. Maximum positive-time flow error was below `1.5e-13` source flow units on all three grids; time zero still differed by 1.0. The independent exact-solution comparison found:

| Intervals per cycle | Maximum final-cycle pressure error, source units | Pressure holdout standardized RMSE |
| ---: | ---: | ---: |
| 200 | 8.01790 | 0.25769 — failed |
| 400 | 2.23148 | 0.06818 |
| 800 | 0.59529 | 0.01687 |

Both finer-grid gates and the predeclared decreasing-error check passed. The [refinement receipt](evidence/flow-endpoint-refinement.json) records source/output hashes and values; the separate [coarse](evidence/flow-endpoint-control-200.json), [400](evidence/flow-endpoint-control-400.json), and [800](evidence/flow-endpoint-control-800.json) audits preserve each result. This is one synthetic 0D model with assumed units. It does not prove convergence for other geometries, integrators or applications, establish a correct initial state, or reverse the original failed default-integrator check.

## Reproduce

Build the Rust tools and prepare `/tmp/heart-label-import` from the synthetic labelmap as in the [labelmap workflow](labelmap-to-multifield-fit-plan.md). Obtain the trusted native solver and set `HEART_SOLVER` to its absolute path. All `/tmp/heart-refine-*` paths below must be new. Python is used for the synthetic fixture and independent audit, not the solver runner.

```sh
set -e
python3 scripts/prepare_endpoint_refinement_cases.py examples/svzerod/rcr.json /tmp/heart-refine-cases
for n in 201 401 801; do
  ./target/release/hemo-sim prepare-vessel --surface /tmp/heart-label-import/surface.vtp --config examples/svzerod/dicom-demo-vessel-setup.json --case /tmp/heart-refine-cases/case-$n.json --output /tmp/heart-refine-prepared-$n
  ./target/release/hemo-sim prepare-0d-inlet --case /tmp/heart-refine-prepared-$n/case.json --data examples/svzerod/synthetic-inlet.csv --config examples/svzerod/inlet-0d-endpoint.json --output /tmp/heart-refine-inlet-$n
done
python3 scripts/make_inlet_fit_observations.py /tmp/heart-refine-inlet-201 /tmp/heart-refine-observations
for n in 201 401 801; do
  ./target/release/hemo-sim fit-0d --solver "$HEART_SOLVER" --prepared /tmp/heart-refine-prepared-$n --segmentation /tmp/heart-label-import --labelmap examples/synthetic-pynrrd-labelmap.nrrd --inlet /tmp/heart-refine-inlet-$n --data /tmp/heart-refine-observations/calibration-inlet.csv --data /tmp/heart-refine-observations/calibration-outlet.csv --config examples/svzerod/dicom-multifield-fit.json --output /tmp/heart-refine-fit-$n
  ./target/release/hemo-sim compare-data --run /tmp/heart-refine-fit-$n/candidate-012 --data /tmp/heart-refine-observations/holdout-inlet.csv --field pressure:INFLOW:branch0_seg0 --output /tmp/heart-refine-holdin-$n --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' --role validation --provenance 'synthetic endpoint-evaluation inlet pressure holdout'
  ./target/release/hemo-sim compare-data --run /tmp/heart-refine-fit-$n/candidate-012 --data /tmp/heart-refine-observations/holdout-outlet.csv --field pressure:branch0_seg0:OUT --output /tmp/heart-refine-holdout-$n --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' --role validation --provenance 'synthetic endpoint-evaluation outlet pressure holdout'
  if python3 scripts/audit_labelmap_flow_fit_demo.py examples/synthetic-pynrrd-labelmap.nrrd /tmp/heart-label-import /tmp/heart-refine-prepared-$n /tmp/heart-refine-inlet-$n /tmp/heart-refine-observations /tmp/heart-refine-fit-$n /tmp/heart-refine-holdin-$n /tmp/heart-refine-holdout-$n > /tmp/heart-refine-audit-$n.json; then
    if [ "$n" = 201 ]; then echo "Expected coarse pressure failure was not observed" >&2; exit 1; fi
  else
    if [ "$n" != 201 ]; then echo "Unexpected finer-grid audit failure" >&2; exit 1; fi
  fi
done
python3 scripts/audit_flow_endpoint_refinement.py /tmp/heart-refine-audit-201.json /tmp/heart-refine-audit-401.json /tmp/heart-refine-audit-801.json /tmp/heart-refine-fit-201 /tmp/heart-refine-fit-401 /tmp/heart-refine-fit-801 > /tmp/heart-refine-summary.json
```

The loop explicitly allows the expected 201-point audit failure and stops on an unexpected finer-grid failure. The final independent audit checks that the coarse failure was specifically the pressure gate and returns nonzero if the declared trend or failure/pass pattern does not hold.
