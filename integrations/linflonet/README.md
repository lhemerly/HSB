# Whole-heart MRI inference worker

This optional environment is separate from the Rust API. It uses published
LinFlo-Net 0.6.0 code and the combined-4 checkpoint, with its original
normalization, 128-cubed working grid and model forward pass. The adapter uses
`highres_template.vtp`, the seven-region template specified by the original
combined-4 configuration, rather than the package's eight-part default.

The [published weights](https://zenodo.org/records/20802633) are CC BY 4.0; the
[package](https://pypi.org/project/linflonet/0.6.0/) is MIT licensed. Preserve their
attribution and terms. No weights or third-party implementation are bundled in
this repository. The model was trained on MM-WHS. Its template can produce a
heart-shaped result without independently proving that a heart is present or
that the supplied acquisition is in domain. Review remains mandatory.

Install Python 3.11 and PyTorch 2.6 first, then this directory's requirements.
The recorded CPU run used PyTorch 2.6.0+cpu and PyTorch3D 0.7.9 built from the
[official source commit](https://github.com/facebookresearch/pytorch3d/tree/33824be3cbc87a7dd1db0f6a9a9de9ac81b2d0ba).
Build PyTorch3D with `--no-build-isolation` after installing PyTorch; select a
CPU or CUDA build for the operator's actual device. GPU execution is unverified
here, and a GPU request never silently falls back to CPU.

Download `LinFlo-Net_weights.zip` from the record above. Its complete archive
MD5 is `bb8415b180f551e30bcb88b68a40e386`, verified for this integration. Put
`best_model.pth` into the configured weights directory. Also put the exact
`linflonet-0.6.0-py3-none-any.whl` there, SHA-256
`52ab98e91f525f85454cbe7309dcb62a31b9738b7b3976a2cb4e2fc3ffc44dc3`.
Extract `linflonet/data/template/highres_template.vtp` from that wheel beside
the checkpoint. The [runtime example](runtime.example.json) pins all three
files; the adapter additionally compares installed vendor Python files with the
wheel before deserializing the trusted pickled model. Only installation paths,
threads and device need changing in the example.

Set `HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG` to that runtime JSON. See the
[API contract](../../docs/exam-reconstruction-api.md) for profile selection.
Direct invocation uses `--input SOURCE.nrrd --weights WEIGHTS --output NEW_DIR
--device cpu --threads 4 --acknowledge-mr-3d`.

The vendor's standard voxel exporter changes grid dimensions for the tested
oblique MR acquisition. This adapter instead transforms the predicted LPS
surface coordinates into original voxel-index coordinates and stencils the
seven regions directly at the original voxel centres. It preserves the vendor's
overlap precedence, writes source-grid NRRD labels and does no label resampling.
The model and its predicted coordinates are unchanged. Run
`python integrations/linflonet/test_rasterize.py` inside this environment for
analytical oblique/anisotropic/reflected-grid controls.

Labels 44..50 represent LV myocardium, LA blood pool, LV blood pool, RA blood
pool, RV blood pool, ascending-aortic blood pool and pulmonary-artery blood
pool. The great-vessel coverage follows the [MM-WHS definitions](https://zmiclab.github.io/zxh/0/mmwhs/data.html),
including their limited proximal trunk extent. These labels do not reconstruct
valve leaflets, scar, fibers, tissue properties or an unloaded reference state.
Temporary vendor surfaces use LPS millimetres. The API's region surfaces use
LPS metres and come from its validated numeric labelmap import.
