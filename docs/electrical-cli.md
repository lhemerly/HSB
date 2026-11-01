# Experimental electrical activation on a tetrahedral mesh

`hemo-sim electrical` runs Heart's experimental Beeler–Reuter 1977 tissue model on a caller-supplied linear-tetrahedral VTU mesh. This is a historical mammalian ionic model with explicitly configured effective diffusion; it is **not a human-calibrated electrophysiology solver**, a complete heartbeat, or software for medical decisions. It does not run an external solver or couple the electrical result to 0D/1D circulation. Separate one-way [static](electrical-mechanics-cli.md) and [dynamic](electrical-dynamics-cli.md) mechanics previews can consume its activation output.

## Synthetic example

The included slab and configuration reproduce the earlier research fixture. The output directory must not exist:

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim electrical \
  --mesh examples/electrical/br77-slab-r2.vtu \
  --config examples/electrical/br77-slab-r2.json --output /private/path/electrical-run
python3 scripts/audit_electrical_demo.py examples/electrical/br77-slab-r2.vtu \
  examples/electrical/br77-slab-r2.json /private/path/electrical-run \
  docs/evidence/br77-slab-traces.json
```

The synthetic case has 625 nodes and 2,304 tetrahedra. It runs one 1 ms pulse followed by unforced evolution to 20 ms, with 27 probe nodes sampled every 0.1 ms. On this machine, `trace.csv`, `activation.csv` and `stimulus.csv` matched the previously audited Heart fixture byte for byte; all 625 nodes crossed its selected threshold. That is a regression and input-path check using the **same implementation**, not independent tissue-solver agreement or clinical validation. The [evidence record](evidence/electrical-cli.json) contains the hashes. Previous synthetic spatial and temporal studies are described in [the slab trace protocol](br77-slab-traces-plan.md).

## Supply a mesh and settings

The input must be a supported serial VTU unstructured grid containing only linear tetrahedra, as described by the [VTU reader](io-formats.md). The `mesh_scale_to_m` factor and `mesh_units_asserted` label are caller assertions; coordinates and connectivity retain their input ordering after scaling. Mesh admission checks basic geometry and topology, not anatomical correctness, registration, tissue labels or all mesh intersections. The input mesh is not copied to the output; retain it privately for reproduction. Probe IDs are zero-based input vertex indices, so verify them after mesh generation.

Copy the example JSON and explicitly select a uniform unit `fiber`, positive longitudinal and transverse effective diffusion in m²/s, time step in ms, number of steps, sampling interval, activation threshold in mV, probe IDs and provenance. Optionally set `equation_variant` to `cellml` or `ceps-rounded`. Omission selects `cellml`; the latter changes three gate-rate coefficients to match the inspected CEPS source convention and does not run CEPS. The resolved choice is recorded in `run.json`. See the [synthetic CEPS-rounded configuration](../examples/electrical/br77-slab-r2-ceps-rounded.json) and [single-cell comparison](ceps-br77-cell-reference.md). BR77 starts from the implementation's fixed default cell state; it is not initialized from patient recordings. The command uses explicit Euler. Its diffusion time-step limit is checked, but that bound alone does not establish ionic stability or numerical convergence.

The one rectangular stimulus pulse is held for `pulse_steps` steps. Its signed `stimulus_ua_mm2` is applied to cells whose **four vertices** lie inside the supplied axis-aligned SI box, then projected to nodes with the model's lumped-volume rule. A positive value denotes inward depolarizing stimulus. The box is a numerical selection, not an anatomical region; no segment labels or fiber fields are imported from the VTU. At least one complete cell must be selected. There is no automatic pacing-site selection, repeated pacing, patient calibration or treatment recommendation.

Current bounds include a 64 MiB mesh input, 5,000 nodes, 25,000 tetrahedra, 80,000 steps, 64 unique probes, 100,000 trace rows, 100 million nodal updates and 200 million cell applications. Construction and stepping check a 120-second cancellation deadline; file I/O is not a hard wall-clock limit. These bounds are resource limits, not stability or safety certification.

The new owner-only directory on Unix contains the supplied `config.json`, `trace.csv` (sampled voltage and cell states at selected nodes), `activation.csv` (first threshold crossing at each node; blank means not observed), `activation.vtu` (the mesh with activation time, activation mask and final voltage), and `stimulus.csv` (projected nodal source and lumped volume). The VTU coordinates are in metres. Its `activation_time_s` field uses `-1` for nodes without an observed crossing, distinguished by the `activated` 0/1 field; `final_voltage_mv` is the final sampled state. An independent numeric check compares mesh geometry, connectivity and point fields; the file has not been visually inspected in a viewer. `run.json` records source and output hashes, configuration identity, work and completion. It is written last; an interrupted or failed run can leave an incomplete directory. Hashes identify bytes but do not authenticate them. Meshes, coordinates, configuration and outputs can contain sensitive information; they are not de-identified, and this preview is not an approved identifiable-patient-data workflow.

## Remaining evidence

The current environment does not have the CEPS/OpenCARP and MPI/PETSc dependencies needed for the proposed independent comparison. The [CEPS candidate](ceps-br77-comparison.md) documents the mapping and unexecuted comparison package. Its configuration and stimulus mapping have not been verified by a CEPS run. Independent electrophysiology-solver agreement, human-relevant ionic models, realistic tissue fibers, patient data, electromechanical feedback, convergence on relevant anatomies and application-specific clinical validation remain open.

A separate [mask-to-volume converter](mask-to-volume-cli.md) can provide a bounded staircase tetrahedral mesh from the viewer's segmentation output. Its synthetic image-to-electrical demonstration does not establish anatomical or physiological accuracy.

A [CEPS-rounded CLI check](electrical-variant-cli-check.md) matched the separate HEART slab example and passed an independent audit of a downstream static mechanics snapshot. Both use synthetic data and do not establish tissue-solver or clinical agreement.
