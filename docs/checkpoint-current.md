# Current engineering checkpoint

The cardiovascular digital twin is substantially implemented but incomplete. No
clinical, production or full-system acceptance is claimed. The source and research
artifacts through the earlier checkpoint are backed up in the private [lhemerly/heart](https://github.com/lhemerly/heart)
repository. The [specification tracker](implementation-status.md) retains the
requirement-level evidence and experiment history; the original
[October 25 checkpoint](../CHECKPOINT.md) remains frozen.

The user's decisions are recorded: retain **individual de-identified scientific
cases**, disclose retention through the API, continue with **public model/CFD
assets**, and accept **approximately 85 ms for ordinary geometric bypass for now**.
The timing decision does not relax stent or complete-pipeline targets.

## Implemented

| Area | Current capability |
| --- | --- |
| Architecture | Eighteen isolated Rust crates, typed physical interfaces, pinned dependencies and Rust 1.88 compatibility. Numerical modules are separate from transport and storage. |
| Inputs and geometry | Bounded clinical, supported DICOM and surface/volume-mesh ingestion; seeded segmentation, surface extraction, spatial queries, centerlines, clipping/capping and visualization exports. General anatomical labeling and robust automatic volume generation remain incomplete. |
| Interventions | Immutable stent, angioplasty, occlusion, bypass and resection revisions with rollback, geometry/material/boundary correspondence and stale-worker rejection. Composed workflows are exposed through REST and MCP. |
| Circulation | Native 0D chambers/valves/circuits, 1D arterial networks/junctions/RCR outlets and conservative closed 0D/1D coupling in twin sessions and both adapters. |
| Physical fields and ports | SI tetrahedral gradients, viscosity, signed flow, mean pressure, pressure power, wall traction, TAWSS and OSI from supplied fields. Flow prescription, conservative face-flow projection and caller-supplied rigid multiport matching are implemented. |
| Neural computation | Released steady-velocity SEGNN inference and a separate configurable MeshGraphNet core on CPU/Vulkan, with reference and stage parity. These numerical implementations do not establish accepted pressure-capable unsteady physics. |
| Native geometry descriptors | Bounded tetrahedral-edge graph distances, deterministic multi-source ownership, mesh-Voronoi coarsening and local distance gradients. The reusable interface accepts admitted geometry only. See [native geodesics](native-geodesic.md). |
| Services and retention | Authenticated REST, six native MCP tools, generated contracts, bounded uploads, live pressure/flow streams, cancellation, expiry, durable individual-case checkpoints, crash recovery and immutable case list/download APIs. |
| Public CFD preparation | Four admitted coronary development volumes and a healthy 701,795-vertex / 3,831,813-tetrahedron volume with complete wall/26-port partition and 201 pressure/velocity snapshots. Exact boundary identity and native field/port witnesses are preserved. Source physical units and timestamps remain unverified. |

## Direct numerical flow research

An isolated D3Q19 lattice-Boltzmann research module now provides CPU and optional hardware Vulkan execution with explicit trial/commit state and cancellation. Fixed synthetic channel and three-dimensional shear benchmarks pass their declared gates on both backends. A separate nonlinear three-component Beltrami case **fails its pressure-refinement gate** on both backends: the middle grid is less accurate than the coarse grid. An independent audit reproduces the failure; a post-hoc pressure trace is suggestive of an acoustic transient but does not establish its cause. This is not acceptance of general 3D flow, clinical accuracy, or 3D/0D/1D coupling. See [direct-flow results](direct-flow-benchmark.md).

An initialization investigation subsequently compared four candidate starts and
tested a continuity correction on new grid sizes with CPU and Vulkan. Both the
candidate and its uncorrected control passed that new test; pressure remained
time/relaxation sensitive. The correction is experimental and the original
pressure-refinement failure remains unresolved. The results and their limitations are preserved in this private checkpoint.

An independently audited [discrete acoustic diagnostic](beltrami-discrete-acoustics.md)
predicts the pressure difference caused by the archived initialization change
within 1.77%, 1.98% and 5.28% across the three original grids. This explains
that measured difference only; it does not resolve the original failure.

A [periodic continuity initializer experiment](periodic-continuity-initializer.md)
derives the correction from incompressible pressure evolution and passes its
declared synthetic formulation checks. On already-observed Taylor–Green grids,
it improves the finest pressure error and worsens the middle-grid error, with
results similar to the previous specialized correction. It is not adopted as a
general initializer and does not resolve the original Beltrami failure.

An independent-reference [mixed-flow test](mixed-flow-benchmark.md) found a
failure of the corrected initializer's pressure time-sensitivity trend on both
CPU and Vulkan; the uncorrected control passed the same fixed checks. The
candidate remains unadopted and the earlier Beltrami failure remains unresolved.

An [f64 follow-up](mixed-pressure-precision.md) shows the corrected mixed-flow
pressure sensitivity trend persists in f64 and the f64 and centered CPU fields
are close. The remaining cause is unresolved; the earlier failures remain.

A [discrete acoustic follow-up](mixed-discrete-acoustics.md) predicts the
archived initialization-induced pressure differences and their contribution to
that trend. It does not establish the cause of the full control error or pass
either failed gate.

A [constrained-population experiment](constrained-lattice-initializer.md)
preserves the original seed moments and improves velocity on the observed
Beltrami grids, but fails pressure refinement on CPU, Vulkan and f64. It remains
an exploratory candidate and does not change the frozen failed benchmark.

A [density-relaxed initialization prototype](density-relaxed-initializer.md)
passes the observed-grid exploratory checks and a separately planned mixed-flow
holdout, where it improves fine-grid velocity and pressure versus a passing
control. Its 48³ CPU initialization took 66.76 s, and the original frozen
Beltrami failure is unchanged. The prototype is not adopted or validated for
general boundaries, anatomy or coupling.

An [adaptive stopping prototype](adaptive-lattice-initializer.md) matched the
fixed initializer on the observed periodic cases and reduced a matched 48³ CPU
initialization from 65.34 s to 4.19 s. It remains experimental, and the original
failed Beltrami gate and general 3D validation gaps remain.

An independent [static passive elasticity component](passive-elasticity.md)
passes synthetic analytical tension and shear checks and both supported Rust
toolchains. It uses fixed reference geometry and does not implement moving-wall
flow, tissue calibration or fluid–structure interaction.
Its [non-affine refinement follow-up](passive-elasticity-refinement.md) failed
the original coarse displacement-order gate and passed a separately planned
finer interval; the original failure remains recorded.

Further local checks show that f64 evolution substantially reduces pressure
time-step sensitivity in the tested periodic cases. A centered-population f32
research prototype matches that f64 reference and has CPU/Vulkan parity on 15
saved periodic cases, including additional grids. With altered continuity-based
initial states it also meets the stated refinement and sensitivity checks on the
original grids; those cases were already observed. It retains rounded-weight
mass drift, lacks independent-case and general-boundary validation, and does not
change the production solver or resolve the original frozen acceptance failure.
The research implementation now also passes a fixed synthetic forced-channel
benchmark with stationary walls on CPU and Vulkan, checked against a separate
f64 reference; this is not validation of anatomical pressure boundaries or FSI.
It also passes a fixed synthetic voxelized circular-tube benchmark on CPU and
Vulkan, with 3.77% fine-grid velocity error and 3.61% flow error. That verifies
one idealized curved wall and does not validate general patient geometry.
A [reusable voxel-flow adapter](voxel-flow-adapter.md) now exposes explicit
fluid/solid masks, CPU/Vulkan trials, commit and cancellation, with the frozen
tube replay and a nonuniform three-dimensional mask check. It is not yet coupled
to circulation and does not provide anatomical boundary or clinical acceptance.
An additional Taylor–Green analytical pressure/velocity test passes on CPU and
Vulkan, while showing a 22.12% coarse-grid pressure error; the separate original
Beltrami pressure-refinement failure is unchanged.
Read-only relative pressure gauges and periodic lattice-link transfer
observations have also been added locally. Independent checks on three saved
synthetic states passed on CPU and hardware Vulkan, including solid obstacles,
periodic wrap and slab mass bookkeeping with collision changes reported. These
measurements do not constitute anatomical ports or 3D/circulation coupling.

An isolated [aligned pressure-plane channel experiment](direct-flow-pressure-boundary.md)
passes its synthetic CPU refinement and storage-aware mass checks. It is not
yet a reusable inlet/outlet adapter or evidence of coupling. Its later
[hardware Vulkan parity test](direct-flow-pressure-boundary-vulkan.md) passed on
the same cases; the original 3D pressure-refinement failure remains unresolved.
A separate [pulsatile pressure test](direct-flow-pulsatile-pressure.md) passed its
fixed CPU/Vulkan fine-grid and flow-reversal checks on the same aligned channel;
its coarse-grid error remains substantial.
A [reusable CPU pressure-channel component](pressure-channel-adapter.md) now
replays the archived steady and pulsatile states exactly and exposes explicit
trial/commit and storage-aware exchanges. A [Vulkan backend](pressure-channel-vulkan-adapter.md)
now supports the same rectangular contract and hardware failure checks. It does not establish a general coupled 3D/circulation solver.

An opt-in [pressure-channel/two-reservoir coupling experiment](pressure-reservoir-coupling-plan.md)
now exchanges mass transactionally on the CPU against a frozen independent
incompressible reference. The 8³, 16³ and 32³ grid cases passed their local
step checks and their errors decreased with joint refinement; the 16³ 2x case
also passed those checks. The 16³ 4x case was rejected before stepping because
its initial channel and reservoir pressures did not match the fixed tolerance.
The overall campaign is therefore **incomplete and failed**, and its planned
timestep-sensitivity gate remains unassessed. Two focused transaction and
rejection tests passed. This is a synthetic staggered research experiment, not
a validated general 3D/0D/1D coupling or a clinical result.

A later [initialization follow-up](pressure-reservoir-initialization-followup.md)
corrects the represented density in the pressure-channel initializer and lets
all five synthetic reservoir cases run. It nevertheless **fails** its fixed
pressure timestep-sensitivity trend; its mass ledgers and reference were
independently audited. The original initialization failure remains recorded.

A [matched f64 diagnostic](pressure-reservoir-precision-diagnostic.md)
reproduces the non-monotonic pressure trend while remaining close to the f32
trajectories, making per-step f32 population arithmetic an unlikely primary
explanation in this case. Rounded inputs and the changing relaxation/discretization
remain possible influences.

A [linear compressible-channel diagnostic](pressure-reservoir-compressibility-diagnostic.md)
failed its first axial-convergence check, then passed a separately specified
finer follow-up. Its predicted pressure shifts oppose the observed lattice
shifts, so that reduced model's compressibility alone does not explain the
trend. The model omits other 3D effects, and the lattice failure remains open.

A [rounded-weight diagnostic](pressure-reservoir-weight-normalization.md)
identified a collision mass source and reduced it substantially by normalizing
weights in a matched f64 experiment. The pressure-sensitivity trend still
fails, and reusable CPU/Vulkan solver changes remain unvalidated.

An opt-in [rest-population collision correction](pressure-channel-conservative-collision.md)
now reduces cumulative collision mass in matched synthetic prescribed-pressure
trials on CPU and hardware Vulkan. Its scoped tests and independent audit pass;
it is not a live coupled validation and the prior pressure failures remain.

A [live corrected-collision reservoir follow-up](pressure-reservoir-conservative-collision.md)
passes its five fixed synthetic CPU cases, including the pressure-sensitivity
trend, while greatly reducing net collision mass. The pressure-trend margin is
small, the cases were already observed, and the original failure is preserved.
General coupling, broader GPU coupling and the separate Beltrami failure remain open.

A separately planned [reversed-flow, asymmetric-reservoir holdout](pressure-reservoir-holdout.md)
passes its four synthetic CPU cases and fixed reference, mass, refinement and
sensitivity checks. It covers one new synthetic parameter family; it does not
resolve the general 3D, broader GPU-coupling or clinical validation gaps.

The [coupling failure contract](pressure-reservoir-failure-contract.md) now
provides progress-aware pure cancellation and the last uncommitted step
diagnostic without exposing a committable partial state. Expanded invalid-input,
overflow, cancellation and rollback tests pass; the frozen holdout rerun matches
every saved step exactly.

A persistent [collision-source budget](pressure-reservoir-collision-budget.md)
can now reject excessive accumulated per-step aggregate numerical mass changes
across split trials and explicit checkpoint restores. The budgeted synthetic
holdout passed and reproduced its prior histories exactly. Per-cell cancellation,
authenticated checkpoint storage and general coupling remain open.

A bounded, versioned [experimental coupling checkpoint](pressure-reservoir-checkpoint.md)
now preserves the channel, reservoirs and collision ledger together. A separate-
process synthetic restart matches the frozen trajectory exactly, and staged
trial states cannot be directly checkpointed. Its digest is not authentication;
the caller owns storage and rollback protection.

An opt-in [hardware Vulkan reservoir-coupling trial](pressure-reservoir-vulkan.md)
now shares the CPU transaction, source budget and rollback rules. Two small
synthetic cases pass CPU/GPU parity and conservation checks; Vulkan was slower
in those measured cases because each step performs two host/device channel
trials. General geometry, performance and clinical acceptance remain open. A separately audited [24³ Vulkan refinement follow-up](pressure-reservoir-vulkan-refinement.md)
passes the frozen synthetic refinement, sensitivity and CPU/GPU parity gates.
Vulkan is slower for the measured cases; the result does not resolve general
geometry, clinical validation or the original failures. This follow-up is local.

An opt-in [CPU channel/0D/1D experiment](pressure-channel-circulation.md)
now connects the pressure channel to two vascular circuit compartments and an
existing 1D network in one rollback-safe transaction. Its synthetic reversed-
flow study and independent ledger audit pass the declared checks; 1D/circuit
timestep differences decrease at a fixed 3D timestep. Independent physical validation and general 3D coupling remain open. A later
Vulkan follow-up is described below.

A separately audited [linear-reference and lattice-refinement follow-up](pressure-channel-circulation-refinement.md)
now passes its fixed synthetic CPU checks across 12³ and 24³ cases. Earlier
finite-volume and uncorrected transform references failed their port-flow gates
and remain recorded. The 16-cell vessel error and reference linearization limit
the result; general and clinical accuracy remain open. This work is local.

A [1D-vessel refinement study](pressure-channel-vessel-refinement.md) failed
its original 64-to-128-cell phase-sensitivity gate. A separately planned
128/256/512-cell follow-up met its own fixed checks, with independently audited
identical 1D substep schedules; the earlier failure remains recorded. This work
is local.

A [hardware Vulkan follow-up](pressure-channel-circulation-vulkan.md) now
passes its predeclared CPU parity, conservation and linear-reference checks on
two synthetic channel/circuit/vessel cases, with an independent audit. Single
Vulkan runs were slower than CPU; this does not establish general 3D or clinical
validation.

A template-bound [joint checkpoint](pressure-channel-circulation-checkpoint.md)
now preserves the channel, circuit, 1D network and collision ledger for that
experimental path. A separate-process synthetic restart exactly matches the
uninterrupted history. Authenticated storage, broader workflow integration and
clinical use remain open. This work is local.

A [host-overhead follow-up](pressure-reservoir-host-overhead.md) avoids redundant
full-field pressure checks and combines population-validation passes while
preserving the tested outputs exactly. Paired synthetic 24³ Vulkan process
wall time fell from 6.80 s to 5.19 s in two samples per version; the CPU was
still faster at 4.42 s. This is local and does not establish general GPU speedup.

A separate [synthetic closed-loop shunt comparison](synthetic-shunt-comparison.md)
now exercises prescribed baseline, increased-resistance and closed-shunt
candidates across three systemic-resistance scenarios. All nine numerical
cases passed their fixed convergence, conservation and terminal-cycle reference
checks. This is an idealized 0D circuit comparison, not a validated septal
repair or a patient result. Its valve-flow sampling sensitivity is documented.
The 0D solver also now exposes independently checked
[integrated connection transfers](circuit-integrated-transfers.md), reducing
the sampled valve-flow balance discrepancy without asserting a clinical or 3D
coupling result.

Local circuit bundles now support [paired scenario sensitivity](circuit-sensitivity.md)
for selected flows, sampled pressures and final volumes. Incomplete numerical
comparisons do not produce scenario envelopes; the results cover only the
supplied scenarios and do not rank or clinically validate interventions.
The 0D solver also provides independently checked [directional transfers](circuit-directional-transfers.md),
which preserve separate forward and reverse connection volumes. An opt-in
[comparison mode](circuit-directional-comparison.md) exposes them locally and
through the bounded HTTP and MCP research interfaces.
The local 0D [energy account](circuit-energy.md) adds idealized storage,
activation and resistive dissipation. Its original unwindowed and 0.2 s-window
long-run checks failed; subsequent 0.05 s and 0.025 s window studies passed their
fixed synthetic gates. These are not 3D, FSI or clinical energy validation.
The solver now also has a [reusable prescribed-candidate comparison](circuit-comparison.md)
with matched scenario inputs, numerical gate outcomes, isolated failures and
retained traces. The nine-case synthetic replay passed. A separate
[local synthetic manifest and replay path](circuit-manifest.md) now records
inputs, outcomes and checksums. A bounded [synthetic HTTP route](circuit-http.md)
now exposes stateless comparisons, as does the [local MCP tool](circuit-mcp.md);
independent physiological validation remains to be built. The 200,000-attempt nominal baseline failed its
work budget; a separately specified 250,000-attempt retry passed the synthetic
checks without changing numerical tolerances.

## Latest evidence and model status

The [healthy-case adapter](healthy-coronary-case.md) now supplies a separate
stratified sample, native geometry features, targets and geometric regional
weights. Its pinned cohort loader prepares four training cases with **253 usable
frames and 36 regional selections**. The [380-source check record](evidence/healthy-coronary-case-checks.json)
preserves all 373 preceding sources and passes authored, independent case and
cohort checks. The original samples/manifests and reserved evaluation remain
unchanged. No new model fit or scientific acceptance is claimed.

The preceding [native check record](evidence/native-geodesic-checks.json) pins **373 source
files** and passes eleven commands. **378 workspace tests pass on each of Rust
1.99 and 1.88**, with formatting and Clippy warnings denied; three explicit
hardware tests are ignored. The [independent geometry audit](evidence/native-geodesic-audit.json)
checks all 27 healthy-volume source queries, every predecessor, local gradients
and quotient topology. All 114 numerical files match exactly across toolchains
and reversed seed ordering. These are numerical/software checks, not clinical
or learned-model accuracy acceptance.

The [healthy reference preparation](coronary-healthy-reference.md) verifies exact
project/result volume correspondence and anchors label surfaces to the exact
solver boundary. Six full-volume field arrays match native decoding. Three
snapshots pass 156 native port comparisons across Rust 1.99 and 1.88. All 201
prepared samples and traces are finite and source-bound; native port witnessing
covers those three snapshots, not every full-volume frame.

The new [geometry-only module and audit](native-geodesic.md) add native port-distance
and gradient witnesses plus a mesh-Voronoi quotient on that volume. The new adapter completes sampled training features and supplies explicit
geometric strata. Anatomical regional validation, sampling convergence and an
accepted model remain unfinished. The existing preparation and training manifests
are preserved.

The latest trained model is **rejected**. It passes all training gates, including
19.502% worst regional velocity error, then fails the frozen development-validation
check: **94.957% global and 155.405% regional velocity error**. Pressure-difference
errors also exceed their limits. See the [training-gated validation](coronary-velocity-gate.md).
Earlier candidate fits, failed preparations and diagnostics remain available;
none is promoted to an accepted solver. Reserved coronary case 0143 and the
sealed AneuG evaluation asset remain unopened.

Earlier GPU evidence includes 208 native CPU/Vulkan stages matching the prior
executable exactly, independent PyTorch parity, and a sampled return-edge graph
median of 46.4 ms after reduction optimization. That is a sampled neural-kernel
measurement; it does not establish full-volume or full-pipeline latency. See
[compact neural reductions](mgn-reduction.md). No new GPU benchmark is claimed
for the geometry-only addition.

## Still missing

1. **Accepted unsteady 3D physics:** resolve and revalidate the direct solver pressure-refinement failure, extend boundary and geometry coverage, verify units and supported domains, extend
   anatomy coverage and obtain a model that passes independent pressure and
   velocity accuracy gates, and validate behavior on changed anatomy.
2. **Complete circulation integration:** connect an accepted stateful 3D model
   conservatively to 0D/1D circulation, field/shear calculations, twin state and
   API feedback. Current rigid maps and supplied-field calculations cover only
   parts of this workflow.
3. **Patient and clinical validation:** anatomical labeling/targeting, cardiac
   calibration, hyperemic FFR, real-anatomy accuracy and the complete
   preoperative/intervention/postoperative workflow.
4. **Remaining geometry, input and numerical coverage:** general Boolean/contact
   robustness, calibrated pressure/plasticity, independent cross-sectional area
   measurements, broader DICOM/irregular-volume support and broader 1D waveform
   and anatomy acceptance.
5. **Performance and deployment:** remaining stent/full-pipeline targets, local
   refresh and hardware coverage, production TLS/connection/resource controls,
   non-pageable raw buffers and complete raw/GPU/allocator cleanup guarantees.
6. **Public dataset operation:** dataset-card metadata, licensing, public hosting
   and operational publication governance. Individual-case storage exists; no
   public scientific dataset is deployed.

## Private backup

Git preserves source, specification, lockfiles, CI configuration, tests, validation
scripts, documentation and evidence summaries. Private release assets preserve
large reference inputs, trained/rejected weights, intermediate arrays, source
snapshots, exact validation executables, logs and failed attempts. Rebuildable
`target/`, Python environments and caches are excluded; version/dependency records
are retained. External research assets remain private backups under their source
terms. No public redistribution or patient validation is asserted.

The latest [healthy-case release](https://github.com/lhemerly/heart/releases/tag/healthy-coronary-case-2026-10-26)
adds the stratified case, training cohort, native witnesses and independent checks.
The [backup coverage record](evidence/healthy-coronary-case-backup-coverage.json)
reconciles **9,625 validation files (44,820,859,744 bytes)** against **38 private
release manifests**. Local archive-member verification and remote uploaded asset
size/digest verification are separate checks.


The new [direct-flow private release](https://github.com/lhemerly/heart/releases/tag/direct-flow-checkpoint-2026-10-26) preserves the complete synthetic direct-flow validation directory, including failures, source snapshots and exact executables. The earlier 38-release coverage record is historical and does not include these new files. Rebuildable `target/`, environments and caches are not backed up. Restore the new files with `gh release download direct-flow-checkpoint-2026-10-26 --repo lhemerly/heart`, verify `SHA256SUMS`, and extract the `.tar.zst` archive from the repository root.


The [October 27 research checkpoint](https://github.com/lhemerly/heart/releases/tag/checkpoint-research-2026-10-27)
adds new validation files since those earlier releases. Its manifest identifies
files by path and SHA-256, and its `SHA256SUMS` covers the archive and manifest.
For restoration, download earlier release assets as required, then download this
release with `gh release download checkpoint-research-2026-10-27 --repo lhemerly/heart`,
verify `SHA256SUMS`, and extract its archive from the repository root. The Git
commit contains the corresponding source, tests, plans and reports. Rebuildable
`target/`, caches and local Python environments are excluded.

The later [reservoir-coupling checkpoint](https://github.com/lhemerly/heart/releases/tag/reservoir-coupling-checkpoint-2026-10-27) backs up 2,550 subsequent research files (186,188,251 bytes) and their per-file manifest. The [coverage record](evidence/reservoir-checkpoint-backup-coverage.json) describes the comparison against earlier manifests and the verified archive members. Download it after the earlier releases, verify `SHA256SUMS`, and extract from the repository root. The descriptions of work as local in individual historical reports refer to their time of writing. Rebuildable environments, caches, nested Git metadata, and symlinks are excluded.

The [circulation and Vulkan checkpoint](https://github.com/lhemerly/heart/releases/tag/circulation-gpu-checkpoint-2026-10-27)
adds 3,228 new or changed research files, including failed attempts, CPU/GPU
studies, source snapshots, executables and logs. The [coverage record](evidence/circulation-checkpoint-backup-coverage.json)
reconciles current data against local copies of 41 preceding release manifests
and records independent verification of every new archive member. Earlier
archives were not redownloaded for this reconciliation. Restore earlier release
assets as required, then download this supplement, verify `SHA256SUMS`, and
extract the archive from the repository root. Rebuildable `target/`, virtual
environments, caches, nested Git metadata and symlinks are excluded.
