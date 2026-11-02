# Human 4D-flow-derived circulation pilot

## Protocol

[Tunedal et al. (2023)](https://doi.org/10.1113/JP284652) describe a cardiovascular model fit to 4D-flow MRI-derived valve and aortic flow curves, cine measurements and blood-pressure summaries. The [authors' pinned public repository](https://github.com/kajtu/cardiovascularavatar_T2D_HT/tree/395ebf587849d7ee92d94a13ecfb1eaedea5622b) includes processed subject-level input values; raw MRI and cohort characteristics are restricted and are not present. This pilot uses the published `Data/inputdata_avatarmodel_P1.mat` (SHA-256 `f95a207bc2369a28319068fc825f134fce85b837688ce0acf452cc2d45462291`). The source is a public research dataset; its input and derived output can still be sensitive and must remain local. No subject-specific source data is committed here. Repository code is MIT-licensed; separately verify data reuse and institutional terms before redistribution.

Use the 40-point processed aortic-valve flow (`data.AV`, first column time in seconds and second column flow in mL/s) as a measured upstream flow waveform. Compare the simulation's downstream aortic flow with the processed ascending-aorta flow (`data.AC`) at the same source time points. These are distinct spatial measurements from the **same 4D-flow MRI acquisition**, not independent subjects, scans, or a clinical outcome. The third data column is not used because its meaning is not independently established here. Match the dataset's time and aortic-valve arrays and verify all extracted fields against their declared dimensions.

Construct a deliberately simplified svZeroDSolver circuit: prescribed valve flow, a single compliant aortic vessel and an RCR outlet. Use the source's subject-level ascending-aorta compliance `paramdata.Caa`, the author's fixed aortic resistance `Raa = 0.01 mmHg s/mL`, and the author's published initial-value formulas `HR = 60/T`, `MAP = DBP + (1/3 + HR*0.0012)*(SBP-DBP)`, `Rtot = MAP/mean(AV)` and `Ctot = mean(AV)/(SBP-DBP)`. Split the estimated `Rtot` as 10% proximal and 90% distal; set distal pressure to zero. That split, the simplified topology and using a brachial-derived MAP as a central model target are assumptions, not fitted or validated patient properties. The original paper's seven-compartment model and parameter estimation are **not reproduced** by this circuit. Time, pressure, volume and flow units are respectively s, mmHg, mL and mL/s, with consistent derived R/C units. The Rust runner's `unverified` label remains because it cannot independently establish units or measurement provenance.

The measured waveform includes samples at both 0 and T and its endpoints differ. Preserve the values: declare a 15 mL/s endpoint tolerance for this source after observing its difference, making the repeated-boundary discontinuity explicit. Do not smooth, alter, or infer missing samples. Select svZeroDSolver's `rho_infty=0` endpoint evaluation, 10 cycles and 801 output samples per cycle; compare the final simulated cycle against the ascending-aorta flow at all 40 source times, with explicit `-9T` time offset and no extrapolation. Also compare its inlet against the input at the same times as a wiring/constraint check, not an independent prediction. Report RMSE, bias and the cycle-boundary errors, together with nominal cuff BP and predicted pressure ranges as non-comparable descriptors; brachial pressure is not central pressure. No clinical or numerical acceptance threshold is applied after seeing results. The resulting scores must not be called clinical validation, image reconstruction, general patient modeling, or an independent outcome assessment.

## Run locally

Install/build the [0D runner and a trusted svZeroDSolver](svzerod-cli.md) first. Python 3 from the standard library is needed only to extract the MATLAB file; the simulation runner is Rust and invokes the existing native solver. By default the preparation script accepts only the exact published P1 file identified above. For another compatible file, supply its expected SHA-256 using `--source-sha256` and its provenance using `--source-url`; the URL is a caller assertion, not independently verified. Download the linked file separately, review its applicable usage terms, and place it at a local path. Its input and outputs are subject-level research data: keep them in a private directory and do not commit them. The following requires new output directories and uses `/tmp` for illustration; use encrypted private storage if your policy requires it.

```sh
SOURCE=/path/to/inputdata_avatarmodel_P1.mat
SOLVER=/path/to/svzerodsolver
PILOT=/tmp/heart-human-flow-pilot
python3 scripts/prepare_tunedal_pilot.py "$SOURCE" "$PILOT"
./target/release/hemo-sim prepare-0d-inlet \
  --case "$PILOT/case.json" --data "$PILOT/valve.csv" \
  --config "$PILOT/inlet-config.json" --output "$PILOT/inlet"
./target/release/hemo-sim --solver "$SOLVER" --case "$PILOT/inlet/case.json" \
  --output "$PILOT/run" --units unverified \
  --provenance 'Published processed MRI flow; simplified human research circuit'
OFFSET=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["comparison_time_offset_s"])' "$PILOT/preparation.json")
./target/release/hemo-sim compare-data --run "$PILOT/run" \
  --data "$PILOT/ascending-aorta.csv" --field flow:branch0_seg0:OUT \
  --output "$PILOT/downstream" --time-scale 1 --time-offset "$OFFSET" \
  --value-scale 1 --value-offset 0 --time-unit s --value-unit mL/s \
  --role unspecified --provenance 'Ascending aortic flow from same MRI acquisition'
./target/release/hemo-sim compare-data --run "$PILOT/run" \
  --data "$PILOT/valve.csv" --field flow:INFLOW:branch0_seg0 \
  --output "$PILOT/inlet-check" --time-scale 1 --time-offset "$OFFSET" \
  --value-scale 1 --value-offset 0 --time-unit s --value-unit mL/s \
  --role calibration --provenance 'Imposed valve-flow boundary; wiring check only'
```

The private output directory contains the prepared case, waveform files, solver result and plot, and each `comparison.json` with per-sample residuals. The preparer sets the output directory to owner-only access; restrict access to its parent and the source file as well. Solver output files can inherit broader file permissions, but are contained in the owner-only directory. The curve measurements and model outputs remain potentially identifying or sensitive even when published under a pseudonym.

For a separate research sensitivity analysis, the preparer supports the mutually exclusive `--acknowledge-discontinuous-inlet` and `--close-inlet-endpoints` options. The first admits the measured endpoint difference without modifying the curve; the second sets both endpoints to their mean and writes `valve-closed.csv` for the inlet while retaining the measured `valve.csv`. The receipt records the policy, endpoint changes and integrated-volume difference. Neither option establishes that the chosen boundary is physiologically valid; see the [ten-case paired study](human-flow-cohort.md#observed-paired-study).

## Observed pilot result

One local run completed with the pinned source and the v35 Linux research-preview solver. A separate script independently read the solver output and both observation files, reproduced linear interpolation for all 40 points per curve, and agreed with the reported RMSE and bias. Residuals below are prediction minus observation:

| Comparison | RMSE (mL/s) | Bias (mL/s) | First / last residual (mL/s) |
| --- | ---: | ---: | ---: |
| Ascending aorta, same MRI acquisition | 20.30 | 6.42 | 2.02 / 2.80 |
| Prescribed inlet, constraint check | 1.81 | 0.28 | 0.00 / 11.44 |

The final inlet residual equals the original endpoint discontinuity: the periodic boundary uses the start of the next cycle at that boundary. Interior values also show interpolation error because the solver samples the waveform on its simulation time grid. The nominal brachial cuff measurements were 86–126 mmHg; the simulated final-cycle aortic outlet pressure ranged approximately 87.9–138.9 mmHg. These are different pressure locations and methods and are reported only as descriptors, not an accuracy score. This one-case result does not establish acceptable error, external reproducibility, or clinical utility.

## Candidate for image-to-flow work

[CoA_MRIData](https://doi.org/10.18742/RDM01-55), from King's College London,
provides geometry MRI and phase-contrast images for 20 post-coarctation-repair
patients. The [publisher API](https://api.figshare.com/v2/articles/16473654)
declares full anonymization, ethics 09-H0802-78 and CC BY-NC-SA 4.0 terms.
These terms restrict commercial reuse. Source images stay outside the repository.

The [bounded preflight](evidence/coa-mri-matched-case-preflight.json) verifies
the 2,308-byte publisher README against its MD5 and reads the ZIP central
directory from a 131,072-byte HTTP 206 range. The full archive is 2,389,903,921
bytes; its publisher MD5 is unverified. Its 175 entries list bSSFP/CEMRA anatomy
and anatomical, magnitude and phase DICOM files for the flow planes. The README
identifies Flow1 as ascending-aortic flow and Flow3 as diaphragmatic flow.

Case 01's bSSFP anatomy and Flow1 anatomical/phase objects have now been
retrieved using bounded archive ranges, with each uncompressed size and ZIP
CRC verified. The anatomy uses Explicit VR Little Endian and declared regular
multiframe geometry. A missing rescale slope exposed a loader compatibility
issue; independent default handling now matches the established DICOM decoder.
The anatomy passes the [private exam API](exam-api.md) upload, preview,
HTML/NRRD retrieval, ownership and deletion checks at 560 × 560 × 200 voxels.
The API also keeps all three multiframe objects separately selectable even
when the flow objects share a Series UID. Identifying tag values were not
logged; publisher anonymization is an assertion, not an independent clearance.

This is imaging integration evidence. Heart segmentation, independently
reviewed frame geometry, phase-to-velocity scaling, timing, model boundaries
and same-case native simulation remain pending. No image-derived flow or
patient-specific simulation has been established.
