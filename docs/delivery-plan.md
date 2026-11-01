# Delivery assessment

Assessment as of November 1, 2026. The full medical heart-simulation suite is unfinished. Useful research modules can be delivered without waiting for every numerical experiment to succeed. The [circulation workbench](circulation-workbench.md) is the current integrated feature; the standalone [DICOM module](dicom-viewer.md) is an additional usable component.

| Area | Can be delivered now | Remaining acceptance work |
| --- | --- | --- |
| Circulation | Native svZeroDSolver 0D and svOneDSolver 1D runners; one-command synthetic experiments; parameter comparisons; bounded fitting; cycle/balance reports; offline plots; retained provenance. | Visual verification, supported binaries, verified units/model parameters, broader solver convergence and independent measurement comparisons. The 0D and 1D examples are separate. |
| Imaging | Rust DICOM loader, slice/3D intensity preview, NRRD export and aligned labelmap import. Real cardiac CT decoding and one preclinical MRI phase have focused checks. | Broader scan compatibility, direct imaging-tool/browser interoperability and expert anatomical review; no complete patient workflow. |
| Volume preparation | The separate TetGen research workflow produces an admitted MRI-derived volume: 80,594 nodes, 285,611 tetrahedra, preserved source surface and positive audited elements. | Anatomical boundary labels, fibers, constitutive parameters, loads and simulation capacity. The experimental preview runners reject this mesh's size. TetGen is an optional external tool, not bundled into Heart. |
| 3D blood flow and mechanics | Experimental Rust components and synthetic tests; a [native svMultiPhysics pipe runner](svmultiphysics-native-pipe.md) completes the pinned external five-step FSI case. | Stored-reference field gates fail and output time metadata is absent. A tighter-stopping control does not remove the discrepancy. Source-matched build, external agreement, refinement/conservation and a matched Heart comparison remain open; earlier custom FSI failures remain failures. |
| Electrical activation | Synthetic Rust activation experiments, an isolated-cell reference comparison, and a prepared CEPS tissue comparison package. | Actual external CEPS tissue execution, spatial/temporal comparison, anatomical conductivities/fibers and electromechanical feedback. |
| Medical applications | Contracts, bounded research data ingestion and provenance mechanisms. | Matched imaging and physiology, independently justified patient parameters, prediction uncertainty, independent outcomes and validation for each intended use. No clinical application is accepted. |

## Delivery order

- [x] Consolidate the proven circulation commands into a single runnable feature with one result index, numerical reports and diagnostics.
- [x] Add 1D endpoint plots and independently compare their complete embedded values with solver output.
- [ ] Verify browser interaction and publish supported binaries with reproducible builds and complete distribution notices. Source functionality and local native execution are delivered; public binary distribution is pending.
- [x] Execute the unchanged pinned [svMultiPhysics pipe bundle](svmultiphysics-offline-bundle.md) locally through a native Rust runner after fixing runtime relocation. Preserve the failed reference comparison.
- [ ] Establish the executable's source revision or build the pinned source, resolve stored-reference field discrepancies and missing output-time metadata, and complete refinement/conservation checks. Accept this benchmark before presenting a 3D solver integration as verified.
- [ ] Add an explicit svMultiPhysics adapter behind the existing Rust orchestration model, first for a bounded solid case with known boundaries and material/load units. Then map reviewed MRI anatomy into it. Do not raise custom preview limits and treat an untested anatomical run as validation.
- [ ] Execute the pinned [CEPS tissue comparison](ceps-br77-run-package-plan.md), resolve numerical differences and expose an adapter only after the run is observed and independently checked.
- [ ] Connect one matched imaging/measurement case to a verified solver path, documenting selection, units, boundaries and uncertainty. Current image-to-fit workflows use synthetic anatomy and observations; processed human flow studies do not include raw same-subject image reconstruction.
- [ ] Add coupled heart mechanics, electrical activation, valves and circulation one validated layer at a time; assess each medical application separately.

## Reuse decision

Keep user-facing orchestration, input admission, case identity and reports in Rust. Use established native solvers as separate processes where they meet a module's needs. Python audit scripts and upstream build tools can remain development tools; the delivered circulation command needs no Python interpreter. A broad rewrite of existing audit code is not on the critical path.

svZeroDSolver and svOneDSolver already execute here. For the next layer, [svMultiPhysics](https://github.com/SimVascular/svMultiPhysics) documents solid, fluid and electrophysiology models, fluid–structure interaction, and a [svZeroDSolver interface](https://simvascular.github.io/documentation/multi_physics.html). This makes extending that solver family a candidate with less integration work than inventing another numerical core; this is an engineering judgment, not an observed Heart 3D result. [CEPS](https://carmen.gitlabpages.inria.fr/ceps/) provides monodomain/bidomain tissue solvers and convergence tooling. The prepared Heart experiment is pinned to CEPS 25.07.04; current upstream documentation describes 26.09.00, so it must not silently replace the pinned configuration.

Stop expanding custom general FSI and numerical variants as the default delivery route. Preserve their experiments and failed gates for diagnosis and comparison. Prioritize a runnable upstream benchmark, a small Rust adapter, a reproducible example and a concrete feature acceptance check. Broader research continues after that delivered slice; the complete medical objective remains open.

No product decision is needed to continue. A native single-rank external 3D run now works here; the next dependency is a source-matched solver build and accepted benchmark, rather than another MPI-capable host. Meaningful patient-specific work also needs appropriately authorized, matched imaging and physiological data with an independently reviewed modeling protocol. These are specific dependencies, not reasons to suspend all other work.
