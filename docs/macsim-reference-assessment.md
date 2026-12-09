# MACSim measured-data reference assessment

Status: **candidate identified; no data downloaded and no Heart comparison run**. This is a laboratory reference for a peripheral arterial network, not a patient dataset or a clinical-validation result.

The [MACSim dataset, version 0.1](https://doi.org/10.5281/zenodo.6415277), and its [accompanying article](https://doi.org/10.3390/data7110145) describe measurements from a physical mock circulation, including four popliteal stenosis scenarios. The dataset record describes 60-second signals sampled at 1 kHz: pressure at multiple locations (mmHg), one flow sensor near the stenosis (mL/s), and a valve-control signal. Channels within a file are aligned; different files are not guaranteed to share a time origin. The record and paper differ in their description of the pressure-channel count, so inspect the files before selecting channels.

This is potentially useful for checking a **local peripheral-vessel model** against measured pressure and flow, provided the inlet and pressure stations, boundary conditions, physical properties and timing can be matched to the experiment. The one measured flow is near the leg stenosis; it must not be substituted for heart or aortic inlet flow. The valve-control trace is not a measured inlet-flow waveform. A held-out interval from the same apparatus can test repeatability, but is not independent patient or clinical validation. Comparing the four files requires explicit time alignment and matching their different configurations.

The published archive is `DatasetMACSimValidation.zip` (25 MB), with MD5 `e86506534e96ea94e507499c6677eb11` according to the Zenodo record. The record requests citation of both the article and dataset. Its rendered license field did not identify a license when checked; verify reuse terms before redistribution. The data is not included in this repository.

## Steps before a comparison can be claimed

1. Obtain the published archive through an authorized network connection, verify its published checksum and record a SHA-256 hash of the original file. Direct retrieval failed in this sandbox because `zenodo.org` did not resolve; no measurements were inspected.
2. Inspect the MAT files, sampling, channels, measurement locations and reference pressures against the paper; reconcile the pressure-channel-count discrepancy. Verify the measurement station and flow sign before converting units or creating a solver case.
3. Define a physically matched local vessel case, source waveform and parameters with documented assumptions. Fix the calibration interval, later holdout interval and comparison metrics before running. A split within one recording is not an independent experiment.
4. Preserve original-data hashes, converted inputs, solver version, model assumptions and both passing and failing results. Review whether the endpoint-initialization issue documented in [the inlet check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/labelmap-flow-to-fit-plan.md) affects the selected interval.

Until these steps are complete, this dataset is a lead, not benchmark evidence for Heart. The existing [image-to-0D workflow](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/image-fit-workflow-cli.md) has only synthetic end-to-end examples and does not automatically construct a MACSim case.
