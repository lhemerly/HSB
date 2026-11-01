# Mouse LV–aorta measured-data pilot

## Prespecified protocol

The [Colebank et al. research guidelines](https://pmc.ncbi.nlm.nih.gov/articles/PMC11442102/) describe pressure–volume and systemic-arterial-pressure measurements in one adult male mouse and a two-compartment LV–aorta model. The authors' [code and processed data](https://github.com/mjcolebank/AJP_Guidelines/tree/4bbb4e6495a76251b1d9ba71ddaeabdd69d3a4d8) include 50 cycles in `AJP_test_data_mouse.mat`; the original measurements are reported at 500 Hz, and the processed traces contain 50 samples per cycle. This is animal research, not a patient or clinical case.

Use the first 25 stored processed cycles to compute pointwise mean LV pressure, LV volume and systemic arterial pressure. Derive the paper's initial model parameters from these means using the authors' `mouse_parameters_newm1.m` formulas: `T=0.11 s`, `PLA=5 mmHg`, `Pcap=20 mmHg`, `Rmv=0.005`, `Rav=0.001`, `Vd=5 µL`, `Tpeak=0.4 T`, `Trelax=0.7 T`, and the measured extrema and mean for `Rart`, `Emax`, `Emin` and `Cao`. Units are mmHg, µL and seconds with corresponding derived units. Do not use the repository's full-50-cycle averages or optimized parameters when preparing this model.

Run the native svZeroDSolver through `hemo-sim` using a pressure source, two piecewise valves, a linear-elastance LV chamber, an arterial compliance and a resistance with distal pressure. The solver computes elastance as `Epass + Emax * activation`, so map the paper’s maximum to solver `Emax = paper Emax - Emin` and set `Epass = Emin`. Use the paper's piecewise-cosine activation, 30 recorded cycles, and 401 saved samples per cycle. Set closed-valve resistance to 100 mmHg s/µL as a finite approximation to the paper's zero reverse flow; record its influence as unresolved until checked. Use the author's fixed two-sample phase shift (`-2` on a 49-interval period), rather than optimizing phase against the holdout. Compare the simulated final cycle to each half's pointwise mean at the 50 reported phase samples, using absolute RMSE and mean bias for all three quantities. Do not tune on the later 25 cycles or call them independent patients; they are consecutive cycles from the same mouse and preprocessing may have used the full recording. Report results descriptively, with no after-the-fact clinical threshold. Preserve errors or solver failure.

This pilot tests the ability to run a published model against actual observations; parameter identifiability, split independence, broader physiology, numerical convergence, calibration and clinical prediction remain open. The source model uses ideal one-way valves whereas svZeroDSolver uses finite closed resistance, and phase/time alignment and implementation choices must be audited. Data licenses and provenance must be verified before redistribution; the original MAT file is not committed here.

## Observed result

The native svZeroDSolver v3.2 executable from the local Linux preview completed the model for all 30 cycles. The following are differences between the model and the mean of each set of 25 processed cycles. No parameter optimization was performed. Bias is model minus measurement.

| Quantity | First 25 cycles RMSE | Later 25 cycles RMSE | Later 25 cycles bias |
| --- | ---: | ---: | ---: |
| LV pressure | 3.549 mmHg | 3.479 mmHg | -3.241 mmHg |
| Aortic pressure | 3.215 mmHg | 3.131 mmHg | -1.770 mmHg |
| LV volume | 2.805 µL | 2.848 µL | -1.006 µL |

The maximum difference between final and preceding-cycle samples was at most 0.000002 in these reported units. An independently coded RK4 integration of the same finite-leak two-state equations gave maximum final-cycle differences from svZeroDSolver of 0.0121 µL for LV volume and 0.0107 mmHg for aortic pressure; the 4,000-versus-8,000 RK4 interval difference was under 0.00004. A subsequent, **post-hoc** external-solver check found that increasing 400 intervals to 800 changed the compared pressure fields by at most 0.0201 mmHg and volume by 0.0095 µL. Increasing closed-valve resistance from 100 to 1,000 changed those values by at most 0.063 mmHg and 0.018 µL. These are descriptive checks on this one case, not prespecified accuracy gates or validation of other models.

The data preparation was cross-checked against independently reshaped NumPy arrays: the largest difference among the three training and three holdout means was `2.85e-14` in the relevant source units. The first attempt was rejected by the runner because it requires output for all cycles. The first completed attempt incorrectly mapped the paper's maximum elastance directly to the solver's additive amplitude. Inspection of svZeroDSolver source exposed that error; the corrected mapping above was used for the reported run. Neither earlier result is counted as acceptance.

[Result and hashes](evidence/colebank-mouse-pilot.json) record the data, executable, case and output identities, as well as the comparison and sensitivity metrics. This pilot is a priori rather than fitted, uses approximate finite-leak valves, and relies on the authors' processing and fixed phase convention. Its holdout is another portion of the same mouse recording, potentially affected by shared preprocessing. It does not establish independent-subject, human, image-derived or clinical predictive performance.

## Reproduce

Obtain `AJP_test_data_mouse.mat` from the pinned [author repository](https://github.com/mjcolebank/AJP_Guidelines/tree/4bbb4e6495a76251b1d9ba71ddaeabdd69d3a4d8) and a trusted native solver. The preparation script checks SHA-256 `4873911c6df07eb8613b91a9af9f8e0f7c84d6b12a803970f6f460cd46bdf124` and accepts only the expected MATLAB v5 layout. Use new private output paths. The scripts use Python's standard library for this research benchmark; the runner and native solver remain separate executables.

```sh
python3 scripts/prepare_colebank_mouse.py /path/to/AJP_test_data_mouse.mat /tmp/colebank-prepared
./target/release/hemo-sim --solver /path/to/svzerodsolver \
  --case /tmp/colebank-prepared/case.json --output /tmp/colebank-run \
  --units unverified --provenance 'Colebank 2024 mouse first 25 processed cycles'
python3 scripts/compare_colebank_mouse.py /tmp/colebank-prepared /tmp/colebank-run /tmp/colebank-comparison.json
python3 scripts/check_colebank_mouse_ode.py /tmp/colebank-prepared/case.json /tmp/colebank-run /tmp/colebank-ode.json
./target/release/hemo-sim --solver /path/to/svzerodsolver --case /tmp/colebank-prepared/case.json \
  --output /tmp/colebank-fine --units unverified --provenance 'mouse pilot time-step sensitivity' \
  --set /simulation_parameters/number_of_time_pts_per_cardiac_cycle=801
./target/release/hemo-sim --solver /path/to/svzerodsolver --case /tmp/colebank-prepared/case.json \
  --output /tmp/colebank-valve --units unverified --provenance 'mouse pilot finite valve sensitivity' \
  --set /valves/0/params/Rmax=1000 --set /valves/1/params/Rmax=1000
python3 scripts/check_colebank_sensitivity.py /tmp/colebank-run /tmp/colebank-fine /tmp/colebank-valve /tmp/colebank-sensitivity.json
```

Run outputs include the prepared and simulated measurements and should be treated as research data. The `unverified` runner label is retained because the executable does not independently verify units; the stated quantities and unit mapping are based on the paper and author code.
