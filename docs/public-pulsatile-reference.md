# Public pulsatile CFD reference

The project now has a reproducible public source of transient three-dimensional velocity and pressure: synthetic case `stable_1` from [AneuG-Flow](https://huggingface.co/datasets/whding123/AneuG-Flow), pinned to dataset revision `2253227047eab52ae5aba79b6b68cad71f368462`. This is a reference-data preparation step toward the pressure-capable surrogate. It is not a trained model, patient validation or a completed 3D solver.

The data is by Wenhao Ding, Yiying Sheng, Simão de Castro, Hwa Liang Leo and Choon Hwai Yap, described in [AneuG-Flow: A Large-Scale Synthetic Dataset of Diverse Intracranial Aneurysm Geometries and Hemodynamics, NeurIPS 2025](https://papers.neurips.cc/paper_files/paper/2025/hash/e2b8ff0035bc9f572a7deefbcbea85bc-Abstract-Datasets_and_Benchmarks_Track.html). The dataset card and paper specify [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Downloaded data is preserved unchanged; our report adds numerical inspection. Attribution and share-alike obligations must accompany any later redistribution of adapted data. The separate public code repositories do not declare a license in the inspected metadata, and no upstream implementation is incorporated into production code.

## Available and inspected

The [asset manifest](../scripts/aneug-assets.json) pins the dataset card, waveform, two surface meshes, inlet coordinates, outlet flow split, volume tensors and wall tensors. Large assets have the publisher's LFS SHA-256; ordinary Git assets have their pinned Git blob identity. The fetcher verifies sizes and content before admitting files, records SHA-256 for every file, reuses only verified existing files and refuses to overwrite an interrupted `.part` download. It does not execute upstream code or download model checkpoints disguised as data.

The [inspection report](evidence/public-pulsatile-inspection.json) covers every supplied value in this case:

| Domain | Snapshots | Sample points per snapshot | Fields |
| --- | ---: | ---: | --- |
| Volume | 80 | 441,558 | 21 float32 arrays: coordinates, velocity, absolute pressure, viscosity, nine velocity derivatives, three pressure derivatives and pressure time derivative. |
| Wall | 80 | 32,858 | Seven float32 arrays: coordinates, wall-shear components and supplied wall-shear magnitude. |

All arrays have consistent dimensions and finite values. Coordinates retain exact point identity across snapshots; the first volume snapshot has 441,558 distinct coordinate rows. The files are loaded with PyTorch's restricted `weights_only=True` mode after hash verification, using memory mapping and without custom pickle-class allowances. Original indexing and values are preserved.

The maximum per-snapshot relative L2 difference between supplied viscosity and the paper's Carreau–Yasuda formula evaluated from supplied gradients is **0.7173%**, conditional on interpreting the raw quantities as SI. The maximum relative L2 difference between supplied wall-shear magnitude and the norm of its supplied vector is **0.5968%**. The report also retains absolute maxima and divergence diagnostics. These are observed differences, not successful CFD validation thresholds. Nonlinear quantities averaged independently at nodes can differ, but that explanation has not been independently established for these exact files.

The inspection took 14.4 seconds on this machine, including rehashing the inputs. This is a data-inspection timing, not inference latency.

## Integration boundaries still unresolved

The paper describes an SI blood law and fixed inlet waveform, and the public export journal names the observed fields. However, the tensor dictionaries contain **no unit metadata, physical timestamps, volume connectivity or pressure-reference offset**. The report therefore preserves source units and snapshot indices. In particular, an `absolute_pressure` tensor is not converted to gauge pressure by subtracting an assumed atmospheric value.

The paper states that these are uniformly sampled second-cycle results. That does not establish the exact timestamp, period or phase origin of each downloaded tensor. A historical public journal also contains example settings that differ from the paper's final setup. Neither example settings nor waveform length are used to invent sample times. The inlet waveform is retained as a source asset rather than assigned unverified time coordinates.

The tensor points are not supplied as a tetrahedral mesh. The surface OBJ meshes do not supply the missing volume connectivity. No nearest-neighbor remapping, inferred tetrahedra, anatomical cap labels or nodal-to-cell correspondence is silently added, so this data is not yet passed to `hemo-fields::VolumeFields` or the circulation boundary integrator.

The published baseline evaluation predicts wall shear stress. The repository also contains [untrained MeshGraphNet code](https://github.com/WenHaoDing/AneuG-Flow/blob/4a090a0f12538deef6fcea88b81afe78ce38152e/new_version/models_mgn/mgn.py) and [pressure/velocity channel preparation](https://github.com/WenHaoDing/AneuG-Flow/blob/4a090a0f12538deef6fcea88b81afe78ce38152e/new_version/loaders_mgn.py). The latter expects a volume mesh for boundary-zone mapping; that mesh is absent from the selected dataset folder. No released pressure/velocity weights were found in the inspected repository. The data's fixed inlet waveform and one-inlet/two-outlet topology also do not establish arbitrary boundary-condition support. A suitable pressure/velocity model, explicit physical input contract, conservative coupled integration and independent held-out geometry validation remain necessary.

## Reproduction and provenance

```sh
python3 scripts/fetch_aneug_assets.py --root data/public-pulsatile-validation
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 python scripts/inspect_aneug_reference.py \
  --root data/public-pulsatile-validation --output /tmp/public-pulsatile-inspection.json
```

The second command requires PyTorch and NumPy. The archived run used the existing reference environment: Python 3.11.14, PyTorch 2.6.0+cpu and NumPy 1.26.4; no new environment or vendor solver was installed. Inspection output must be a fresh path. Large files total approximately 3.05 GB; they remain outside ordinary Git.

The [check record](evidence/public-pulsatile-checks.json) verifies the preceding 260 source files are unchanged and pins the three new preparation files. It records content checks and failure behavior rather than claiming a new Rust, GPU or inference acceptance run. Raw assets, metadata inventories, inspected source excerpts, paper, successful logs and helper scripts are preserved in the [private reference-data release](https://github.com/lhemerly/heart/releases/tag/public-pulsatile-reference-2026-10-25). This reference remains separate from retained individual scientific cases and the eventual public dataset service.
