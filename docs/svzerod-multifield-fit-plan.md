# Two-field joint fit: synthetic RCR check

Before running, use the same synthetic exact RCR solution and the same 25-pair grid as the [single-field ambiguity study](svzerod-joint-fit-plan.md). Fit inlet pressure at the existing calibration times and outlet pressure at the existing outlet comparison times. These two sets now both serve as **calibration** data. Each point has assumed standard deviation 1 in source numerical pressure units. The v3 objective pools all standardized residuals: `sqrt(sum((prediction-observation)^2 / stddev^2) / total_count)`. Use a 0.01 score band.

Require all 25 native solver runs to complete and the band to contain only the generating pair `(R=100, Rp=1000)`. Require its combined standardized RMSE below 0.2 and the best other pair's score to exceed the minimum by at least 1. Compare its inlet and outlet pressure at a third set of disjoint sample times with the same exact solution; require each holdout RMSE below 0.2. Recompute each candidate's combined score independently from native output CSVs and both observation files, verify the saved identities and all three time sets, and report any failures. The gates are informed by previous synthetic experiments. All fields and times derive from the same idealized model; this does not establish clinical calibration, statistical identifiability or generalization to real patients.

## Observed result

All 25 runs completed. The selected pair was `(100,1000)`, the sole pair in the declared score band. Its combined standardized RMSE was `0.1062701`; the next-lowest candidate scored `19.9421`. At the third set of times, the inlet and outlet standardized RMSE values were each `0.1067228`. The independent audit recalculated every pooled score from both raw solver fields and both calibration files, checked per-channel scores and candidate hashes, and verified the time sets. The [receipt](evidence/svzerod-multifield-fit-example.json) retains results and hashes. This checks the implementation under the stated synthetic assumptions only.

To reproduce, first generate observations using [the fit guide](svzerod-fit.md). Then use new output paths:

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case examples/svzerod/rcr.json --data /tmp/heart-fit-obs/calibration.csv \
  --data /tmp/heart-fit-obs/calibration-outlet.csv \
  --config examples/svzerod/rcr-multifield-fit.json --output /tmp/heart-multifield-fit
./target/release/hemo-sim compare-data --run /tmp/heart-multifield-fit/candidate-012 \
  --data /tmp/heart-fit-obs/joint-holdout-inlet.csv --field pressure:INFLOW:branch0_seg0 \
  --output /tmp/heart-multifield-holdout-inlet --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' \
  --role validation --provenance 'synthetic exact inlet holdout, same model'
./target/release/hemo-sim compare-data --run /tmp/heart-multifield-fit/candidate-012 \
  --data /tmp/heart-fit-obs/joint-holdout-outlet.csv --field pressure:branch0_seg0:OUT \
  --output /tmp/heart-multifield-holdout-outlet --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' \
  --role validation --provenance 'synthetic exact outlet holdout, same model'
python3 scripts/audit_rcr_multifield_fit_demo.py /tmp/heart-fit-obs /tmp/heart-multifield-fit \
  /tmp/heart-multifield-holdout-inlet /tmp/heart-multifield-holdout-outlet
```
