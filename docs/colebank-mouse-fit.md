# Exploratory multi-channel fit to the mouse LV–aorta case

## Protocol

Build on the [published mouse comparison](colebank-mouse-reference.md) and retain its independently derived a priori parameters, period, model, finite-leak valve approximation and solver. The previous pilot already reported errors against the last 25 cycles; the choice of this follow-up may therefore be informed by those results. These same-animal cycles are a **previously inspected evaluation set**, not a blinded or independent validation set.

Fit the first 25 processed cycles by varying (1) the solver's passive elastance `Epass` and (2) the arterial resistance `R` across `0.8, 0.9, 1.0, 1.1, 1.2` times their a priori values: a 5 × 5 finite grid. The active elastance amplitude remains fixed, so changing `Epass` changes both minimum and peak elastance. Keep all other parameters unchanged. The grid is an exploratory modeling choice, not published physiological bounds or an uncertainty interval.

Use all three measured channels (LV pressure, aortic pressure and LV volume) with constant normalization scales 10 mmHg, 10 mmHg and 5 µL, respectively. These are arbitrary weighting choices, not measured standard deviations. Take one set of 49 unique phase samples per channel, omitting the duplicate cycle endpoint, and transform the authors' fixed two-sample phase shift by rotating observations into solver phase. Score the final simulated cycle using the Rust `fit-0d` pooled standardized RMSE. Preserve the full grid, per-channel scores and the baseline pair. Define the score band as 0.01 for descriptive inspection only. Evaluate the best pair and baseline against both first and last 25 cycles using the same 49 phases, reporting unweighted per-channel RMSE and bias as well as the pooled weighted score. Do not adjust weights, phase, grid or choice of model based on evaluation results during this run. The fitted values are grid choices, not physiological estimates or clinical predictions.

## Observed result

All 25 external-solver candidates completed. The lowest training score was `0.37714`, versus `0.42853` for the a priori pair (candidate 12). The selected candidate (13) kept `Epass = 0.1458293 mmHg/µL` and increased arterial resistance by 10% to `0.2950587 mmHg s/µL`. Candidates 7 and 13 both fell within the arbitrary 0.01 score band. These two pairs, not every combination of their individual ranges, constitute that band.

On the previously inspected later 25 cycles:

| Quantity | A priori RMSE | Selected-grid RMSE | Selected-grid bias |
| --- | ---: | ---: | ---: |
| LV pressure | 3.488 mmHg | 2.645 mmHg | -2.305 mmHg |
| Aortic pressure | 3.161 mmHg | 2.828 mmHg | 0.741 mmHg |
| LV volume | 2.864 µL | 2.658 µL | -0.588 µL |

The pooled weighted evaluation score decreased from `0.42808` to `0.37970`. These scores are specific to the chosen normalizers. Values differ slightly from the earlier pilot table because this experiment uses 49 unique phases instead of 50 samples with a repeated modeled endpoint. The values do not establish that either parameter is uniquely identifiable.

An independent audit checked all case mutations, recorded solver and output identities, recomputed all 25 pooled training scores to within `9e-16`, and verified the minimum and score band. It also calculated the evaluation metrics directly from the solver CSVs. Separate Rust `compare-data` runs for the three selected-case evaluation channels agreed with the independent RMSE and bias to within `1e-10`; they were labeled `unspecified` because the dataset had already been inspected. A separate check verified the phase rotation against the preceding pilot's data. See [recorded hashes and metrics](evidence/colebank-mouse-fit.json).

This is a research fit to one preprocessed animal recording. It is not a blinded holdout, an independent subject, a human or clinical validation, or a result of automatic anatomical segmentation. It does not estimate uncertainty, explore all parameter correlations, establish identifiability or verify the weighting choices.

A follow-up [single-command fit and comparison](standalone-fit-holdout-check.md) reproduced these evaluation scores using the Rust runner.

## Reproduce

Acquire the original MAT file and generate the a priori case as described in the [first pilot](colebank-mouse-reference.md#reproduce). The preparation requires that case's exact SHA-256 and the pinned source dataset; new output paths are required.

```sh
python3 scripts/prepare_colebank_mouse_fit.py /path/to/AJP_test_data_mouse.mat /tmp/colebank-prepared/case.json /tmp/colebank-fit-input
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case /tmp/colebank-prepared/case.json \
  --data /tmp/colebank-fit-input/training-plv.csv \
  --data /tmp/colebank-fit-input/training-pao.csv \
  --data /tmp/colebank-fit-input/training-vlv.csv \
  --config /tmp/colebank-fit-input/fit.json --output /tmp/colebank-fit
python3 scripts/audit_colebank_mouse_fit.py /tmp/colebank-fit-input /tmp/colebank-fit /tmp/colebank-fit-audit.json
```

The fit receipt supplies `best_index`; do not assume a particular candidate for other cases. Its evaluation files can be compared with `hemo-sim compare-data` using the same fields and transforms as `fit.json`, with a new output directory per field. The preprocessing and audit use standard-library Python; the actual fitting and comparison executables are Rust and svZeroDSolver.
