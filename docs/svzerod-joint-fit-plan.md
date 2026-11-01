# Joint-resistance ambiguity check

Before the run, use the existing [synthetic RCR fit](svzerod-fit-plan.md) and exact-solution observations. Search the full 5×5 Cartesian grid of vessel resistance `R = [80,90,100,110,120]` and RCR proximal resistance `Rp = [980,990,1000,1010,1020]`. The calibration field is inlet pressure, where the exact relation is `Pc + (R+Rp)q`. The generated truth is `R=100`, `Rp=1000`. Keep the other parameters and solver grid fixed. Use standardized RMSE with unit assumed standard deviations, and declare a near-best score difference of 0.01. This is an explicit numerical score band, not a confidence interval.

Require all 25 native solver runs to complete and the independently recalculated score band to include exactly the five pairs with `R+Rp=1100`. Require the projected ranges to cover `R` from 80 to 120 and `Rp` from 980 to 1020, while retaining each paired result so ranges cannot be mistaken for independent combinations. To show that another observable can constrain this particular ambiguity, compare the exact-solution **outlet-pressure** holdout at disjoint times against the true pair `(100,1000)` and the compensating pair `(80,1020)`. Require their standardized RMSE respectively below 0.2 and above 20. These gates are informed by the earlier synthetic fit and source equations; they are not a blinded validation or proof of identifiability in other models. The two observation fields and both time sets come from the same mathematical model, not independent patients or measurements.

## Observed result

All 25 native-solver runs completed. The declared 0.01 score band contained exactly `(80,1020)`, `(90,1010)`, `(100,1000)`, `(110,990)` and `(120,980)`. Their standardized inlet-pressure RMSE values were approximately `0.105815394375`, differing only at numerical precision on this run. The reported mathematical minimum was `(120,980)`, not the synthetic generating pair `(100,1000)`; treating that minimum as a uniquely identified estimate would be misleading. The projected ranges were 80–120 and 980–1020, but only the listed paired combinations were selected.

At the separate synthetic outlet-pressure holdout times, the true pair had standardized RMSE `0.106723`, while `(80,1020)` had `56.4618`; both predeclared gates passed. An independent audit recomputed all 25 inlet scores and both outlet scores from the native solver CSVs, checked the receipts and verified disjoint calibration/holdout times. The [receipt](evidence/svzerod-joint-fit-example.json) preserves scores and hashes. These observations concern a single synthetic model with assumed standard deviations and do not establish clinical or general statistical identifiability.

To reproduce, generate the observations with the commands in [the fitting guide](svzerod-fit.md), then use new output directories:

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case examples/svzerod/rcr.json --data /tmp/heart-fit-obs/calibration.csv \
  --config examples/svzerod/rcr-joint-fit.json --output /tmp/heart-joint-fit
./target/release/hemo-sim compare-data --run /tmp/heart-joint-fit/candidate-012 \
  --data /tmp/heart-fit-obs/holdout-outlet.csv --field pressure:branch0_seg0:OUT \
  --output /tmp/heart-outlet-true --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' \
  --role validation --provenance 'synthetic exact outlet, same model'
./target/release/hemo-sim compare-data --run /tmp/heart-joint-fit/candidate-004 \
  --data /tmp/heart-fit-obs/holdout-outlet.csv --field pressure:branch0_seg0:OUT \
  --output /tmp/heart-outlet-compensating --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' \
  --role validation --provenance 'synthetic exact outlet, same model'
python3 scripts/audit_rcr_joint_fit_demo.py /tmp/heart-fit-obs /tmp/heart-joint-fit \
  /tmp/heart-outlet-true /tmp/heart-outlet-compensating
```
