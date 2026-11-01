# Delivery assessment

Assessment as of November 1, 2026. The full medical heart-simulation suite is unfinished. Useful research modules can be delivered without waiting for every numerical experiment to succeed. The [circulation workbench](circulation-workbench.md) is the current integrated feature; the standalone [DICOM module](dicom-viewer.md) is an additional usable component.

| Area | Can be delivered now | Remaining acceptance work |
| --- | --- | --- |
| Circulation | Native svZeroDSolver 0D and svOneDSolver 1D runners; one-command synthetic experiments; parameter comparisons; bounded fitting; cycle/balance reports; offline plots; retained provenance. | Visual verification, supported binaries, verified units/model parameters, broader solver convergence and independent measurement comparisons. The 0D and 1D examples are separate. |
| Imaging | Rust DICOM loader, slice/3D intensity preview, NRRD export and aligned labelmap import. Real cardiac CT decoding and one preclinical MRI phase have focused checks. | Broader scan compatibility, direct imaging-tool/browser interoperability and expert anatomical review; no complete patient workflow. |
| Volume preparation | The separate TetGen research workflow produces an admitted MRI-derived volume: 80,594 nodes, 285,611 tetrahedra, preserved source surface and positive audited elements. | Anatomical boundary labels, fibers, constitutive parameters, loads and simulation capacity. The experimental preview runners reject this mesh's size. TetGen is an optional external tool, not bundled into Heart. |
| 3D blood flow and mechanics | A [source-matched native svMultiPhysics build and Rust runner](svmultiphysics-source-build.md) passes the five-step FSI pipe regression. The [native static solid feature](native-solid.md) accepts explicit tetrahedral meshes, SI elastic properties, fixed faces and normal loads, with an offline deformation view. Five affine traction controls and a finer pressure-cylinder study pass scoped checks. A [fixed passive NeoHookean LV startup](svmultiphysics-lv.md) passes all eight upstream field/time gates and has an offline five-frame view. [One-second inflation experiments](lv-inflation.md) add pressure/stiffness controls and twenty-frame reports, while both temporal studies remain failed. | Visual review, accepted temporal/spatial refinement and anisotropic/active tissue, anatomical boundary preparation, full cardiac cycles and a matched Heart comparison. Earlier image-based and custom FSI failures remain failed. |
| Electrical activation | Synthetic Rust activation experiments, an isolated-cell reference comparison, and a prepared CEPS tissue comparison package. | Actual external CEPS tissue execution, spatial/temporal comparison, anatomical conductivities/fibers and electromechanical feedback. |
| Medical applications | Contracts, bounded research data ingestion and provenance mechanisms. | Matched imaging and physiology, independently justified patient parameters, prediction uncertainty, independent outcomes and validation for each intended use. No clinical application is accepted. |

## Delivery order

- [x] Consolidate the proven circulation commands into a single runnable feature with one result index, numerical reports and diagnostics.
- [x] Add 1D endpoint plots and independently compare their complete embedded values with solver output.
- [ ] Verify browser interaction and publish supported binaries with reproducible builds and complete distribution notices. Source functionality and local native execution are delivered; public binary distribution is pending.
- [x] Execute the unchanged pinned [svMultiPhysics pipe bundle](svmultiphysics-offline-bundle.md) locally through a native Rust runner after fixing runtime relocation. Preserve the failed reference comparison.
- [x] Build the pinned solver and VTK SDK sources, link the binary/build/run identities and pass the unchanged field/time gates for this five-step regression. Earlier failed results remain intact.
- [ ] Extend this bounded result through spatial/temporal refinement and conservation checks before claiming general 3D physical acceptance.
- [x] Add a native svMultiPhysics static-solid adapter with explicit boundaries, SI material/load units, retained outputs and an offline result view. Five affine analytical controls pass their fixed physical gates. This is a general input workflow with narrow observed numerical acceptance.
- [x] Run a [non-affine pressure-cylinder refinement](native-solid-cylinder.md) with the native adapter. Preserve the original n=2/4/8 stress failure; the predeclared n=4/8/16 follow-up passes unchanged limits. The generator is a Rust feature with a separate development audit.
- [x] Reproduce the pinned [passive NeoHookean LV startup](svmultiphysics-lv.md) through the shared Rust/native runner. All eight upstream field/time gates pass; bundled inputs and a five-frame offline deformation view are delivered. This is one fixed idealized case, not a general nonlinear patient workflow.
- [x] Deliver [full prescribed LV inflation experiments](lv-inflation.md) with bounded pressure/stiffness controls, four time grids and twenty-frame reports. Original/effective inputs and every native step residual are retained and checked. Two parameter examples execute.
- [ ] Resolve the **failed original and finer LV temporal studies**. All three trace-reduction gates fail, and velocity still differs by 30.5% between the finer pair. Successful runs are not accepted temporal accuracy.
- [ ] Verify the solid/LV views visually and extend nonlinear tissue acceptance through full-loading validation, refinement and anisotropy. Neither the affine controls nor one cylinder refinement accepts dynamics or general anatomical mechanics.
- [ ] Map reviewed MRI anatomy, boundary labels and justified material/load choices into the native adapter. No anatomical simulation has run; custom preview limits are not the delivery route.
- [ ] Execute the pinned [CEPS tissue comparison](ceps-br77-run-package-plan.md), resolve numerical differences and expose an adapter only after the run is observed and independently checked.
- [ ] Connect one matched imaging/measurement case to a verified solver path, documenting selection, units, boundaries and uncertainty. Current image-to-fit workflows use synthetic anatomy and observations; processed human flow studies do not include raw same-subject image reconstruction.
- [ ] Add coupled heart mechanics, electrical activation, valves and circulation one validated layer at a time; assess each medical application separately.

## Reuse decision

Keep user-facing orchestration, input admission, case identity and reports in Rust. Use established native solvers as separate processes where they meet a module's needs. Python audit scripts and upstream build tools can remain development tools; the delivered circulation command needs no Python interpreter. A broad rewrite of existing audit code is not on the critical path.

Use source-pinned svMultiPhysics for the next 3D solid and FSI feature, based on
the reproduced pipe regression. Keep the custom numerical solvers available for
research comparisons and preserve their failed gates. They are no longer the
default route for delivering new 3D features. Each added native case still needs
its own boundary/material contract, refinement and conservation evidence.

svZeroDSolver and svOneDSolver already execute here. For the next layer, [svMultiPhysics](https://github.com/SimVascular/svMultiPhysics) documents solid, fluid and electrophysiology models, fluid–structure interaction, and a [svZeroDSolver interface](https://simvascular.github.io/documentation/multi_physics.html). This makes extending that solver family a candidate with less integration work than inventing another numerical core; this is an engineering judgment, not an observed Heart 3D result. [CEPS](https://carmen.gitlabpages.inria.fr/ceps/) provides monodomain/bidomain tissue solvers and convergence tooling. The prepared Heart experiment is pinned to CEPS 25.07.04; current upstream documentation describes 26.09.00, so it must not silently replace the pinned configuration.

Stop expanding custom general FSI and numerical variants as the default delivery route. Preserve their experiments and failed gates for diagnosis and comparison. Prioritize a runnable upstream benchmark, a small Rust adapter, a reproducible example and a concrete feature acceptance check. Broader research continues after that delivered slice; the complete medical objective remains open.

No product decision is needed to continue. Native source-matched FSI reproduction and a bounded static-solid feature now run here. Next are resolving LV dynamic sensitivity, broader nonlinear/spatial validation, anisotropic/active tissue and reviewed anatomical preparation. Meaningful patient-specific work also needs appropriately authorized, matched imaging and physiological data with an independently reviewed modeling protocol. These are specific dependencies, not reasons to suspend all other work.
