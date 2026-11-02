# GPU execution status

GPU numerical execution is the next delivery priority. The current measured
6.02–8.25% synthetic-LV displacement-trace error is a useful research-release
baseline; the original tighter benchmark failures remain recorded. Further
precision work is separate from delivering the existing modules on the GPU.
The subsequently completed mixed-formulation experiment improves the same trace
errors to 1.68–2.15%; its Rust runtime admission remains pending. Patient-specific
and full coupled-heart accuracy remain unfinished.

## Observed environment

The [runtime preflight](evidence/gpu-runtime-preflight.json) detects the AMD
RX 6600 XT / Navi 23 PCI device and the amdgpu kernel driver. This execution
environment has neither `/dev/dri` nor `/dev/kfd`. `vulkaninfo --summary` fails
physical-device enumeration, and the installed OpenCL loader exposes no GPU.
Real GPU execution is therefore unverified and currently blocked here by
device visibility. No software device is accepted as GPU execution.

The preflight is a development diagnostic using Python's standard library:

```sh
python3 scripts/check_gpu_runtime.py /tmp/new-heart-gpu-preflight.json
```

It writes the result even when no GPU is exposed, exits nonzero in that case,
and distinguishes API enumeration from numerical execution. A GPU-enabled
runner is required for hardware tests. The released simulation workflow
remains Rust plus separate native solvers; this diagnostic adds no Python
dependency to that workflow.

## Reuse path

The pinned svMultiPhysics source already provides `PetscLinearAlgebra` and
`petsc_impl.cpp`. Its implementation reads a PETSc configuration file and calls
`KSPSetFromOptions`, `VecSetFromOptions` and `MatSetFromOptions`. Its build accepts
an `SV_PETSC_DIR` installation. The current benchmark uses FSILS on the CPU.

[PETSc's GPU backend documentation](https://petsc.org/release/overview/gpu_roadmap/)
lists AMD support through HIP, OpenCL/ViennaCL and Kokkos. An appropriate driver
and backend must be verified on the actual RX 6600 XT. General AMD support does
not establish compatibility or performance on this machine.

The first integration targets GPU linear solves through this existing interface.
Finite-element assembly initially remains on the CPU; this is a hybrid numerical
execution path. Further assembly offload should follow measured cost. The native
CPU case and original executable remain as the reference.

## Acceptance work

- [x] Verify current PCI hardware, device visibility and available APIs.
- [x] Identify the existing native PETSc integration hooks and supported AMD routes.
- [ ] Build an isolated GPU-capable native profile with its dependency/build identities.
- [ ] Exercise a real GPU solve and retain device identity and backend logs.
- [ ] Run the same heart case on CPU and GPU; compare observables and stopping status.
- [ ] Record wall time, transfers and memory, with any remaining CPU work explicit.
- [ ] Deliver the GPU profile through the Rust workflow and runnable package.

No GPU simulation, CPU/GPU parity or performance result has been observed yet.

## Remaining accuracy coverage

The current 6–8% figure measures two displacement probes on one idealized LV
against other published implementations. It is not a single accuracy figure
for every cardiac output. Independent cardiac stress/volume checks, accepted
electrical-mechanical stopping, full valve/circulation coupling and independent
patient-specific calibration/outcome validation remain open. Existing failed
electromechanical stopping and temporal studies stay visible. These limits
define the current research features and the work needed for the full medical goal.
