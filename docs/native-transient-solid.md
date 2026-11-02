# Image-derived passive transient mechanics

Current source extends the owned anatomy/model/run API with explicit inertial
neo-Hookean/ST91 dynamics through svMultiPhysics. The v25 archive predates this
extension. Runtime preparation and execution remain Rust plus the native solver;
Python/NumPy are independent development checks. The
[v26 local archive](linux-preview.md) includes this profile and its packaged controls.

Use the existing model-upload setup part with `constitutive_model` set to
`neo_hookean_st91` and an explicit `dynamics` object:

```json
{
  "density_kg_m3": 1060,
  "time_step_seconds": 0.002,
  "number_of_steps": 6,
  "output_interval_steps": 2,
  "pressure_ramp_seconds": 0.006
}
```

This is the `dynamics` fragment, not the full setup. The complete
[CT transient setup](../examples/native-solid/ct-myocardium-transient-setup.json)
includes material, source-interface pressure, artificial supports and assumptions.
It starts from zero displacement, velocity and acceleration in the supplied
geometry, asserted stress-free by the caller. Density, pressure, timing and tissue
properties are numerical-control assumptions; no patient measurements are inferred.

Omitting `dynamics` preserves static defaults. Transient cases use
`heart-native-transient-neo-hookean-solid-case-v1`, positive finite density/time
controls and a positive ramp duration no longer than the simulation. The frame
cadence must divide the step count and save the final step. The I/O budget permits
2..1024 saved frames; native step counts must fit signed 32-bit representation.
Existing file, decoded-array, memory, CPU, wall-time and aggregate-storage budgets
still apply. Output cadence reduces retained files, not the integration work.

Current source optionally accepts `nonlinear_relative_tolerance` in `dynamics`:
positive finite, at most `1e-6`, default `1e-10`. It configures native stopping and
the every-step receipt check consistently. The chosen tolerance is retained;
physical accuracy needs separate evidence. Trusted operators can configure
[longer anatomy time budgets](native-active-cycle.md#longer-anatomy-jobs).

The integrator uses generalized-alpha spectral radius 0.5. In the pinned native
implementation, stress and follower geometry use the weighted force stage while
the Neumann loader reads the endpoint clock. Generated pressure files shift that
clock by one-third of a step so pressure is evaluated at the same force stage.
The physical waveform remains a linear ramp from zero to the declared pressure,
clamped afterward. Integration coefficients and the clock offset are retained.
All steps must pass nonlinear stopping, including steps without saved output.
The integration scheme supplies numerical damping; no physical tissue viscosity
is fitted in this profile.

`displacement.json` retains final-frame positions/displacement for existing
clients and adds a `frames` index with physical seconds, native artifact paths,
maximum displacement/velocity/acceleration, deformation Jacobians and reference
consistent-mass kinetic energy. Each indexed VTU carries `Displacement` (m),
`Velocity` (m/s) and `Acceleration` (m/s^2). The existing owned artifact route serves
every saved frame after restart. The legacy HTML report displays the final frame;
the standalone visualizer can consume the sequence. Routes and run settings stay
the same. `completed_unvalidated` retains its original meaning.

## Numerical evidence

The [eight-case modal study](evidence/native-transient-acceptance.json) compares
independent P1 stiffness/consistent mass and an analytical modal ramp response on
two meshes and four time grids. All current error/refinement/stopping gates pass.
On the finest grid, displacement errors are below 0.017%, velocity below 0.12%
and acceleration below 2.1%. The earlier tiny-load stopping failures, initial
endpoint-clock controls and failed acceleration grid are retained separately.
These are small-amplitude discrete-system checks, not anatomical convergence or
patient accuracy.

The [synthetic API control](evidence/native-transient-synthetic-api.json) completes
12 inertial steps, serves frames 4/8/12 and verifies every model/run artifact hash
after restart. Foreign ownership and unsaved-frame requests reject; replacing
anatomy preserves the model snapshot. The [corrected CT API control](evidence/native-transient-ct-api.json)
also completes on 189,596 vertices and 763,223 tetrahedra: six 2 ms steps, with
saved frames at 4, 8 and 12 ms. Native CPU execution takes 429.12 seconds; the
complete API test takes 674.99 seconds. All 68 artifact downloads (566,310,765 bytes)
pass size/hash checks after restart. The original reconstruction/correction is
reused; inference is not rerun in this continuation control.

Independent checks pass exact placement of 100,223 LV-interface pressure facets
and all six steps of finite-strain internal force, consistent-mass inertia,
support reaction/momentum balance, positive deformation and Newmark kinematics.
Only three native frames are saved; odd-step states are reconstructed as described
below. This accepts the specified discrete numerical control and does not establish
anatomical time/space accuracy. [Focused verification](evidence/native-transient-verification.json)
also records API/codec/store regressions, Rust 1.88, Clippy and format checks.
All twelve legacy static nonlinear controls and the legacy static API/native
restart control also pass; static defaults and their retained evidence remain
available.

Reproduce the component study with:

```sh
python3 scripts/run_native_transient_acceptance.py \
  --heart /path/to/current/hemo-sim \
  --native-config /private/native-runtime.json \
  --output /private/new-transient-controls
```

The default is the separately declared four-grid 20 Pa protocol. Earlier protocols
remain selectable with `--protocol`. The independent
[balance protocol](evidence/native-transient-balance-protocol.json) additionally
reassembles finite-strain force, inertia, follower pressure and Newmark kinematics
for saved strides one or two; stride two reconstructs intermediate states from
both endpoint velocities and checks the displacement relation independently.

Passive pressure response supplies no activation, fibers, prestress estimation,
valves, fluid/circulation feedback or physiological calibration. Anatomical spatial
and temporal studies, measured-physiology comparisons, full beating-heart coupling,
GPU execution and medical validation remain open.

Current source separately adds optional [prescribed active fiber stress](native-active-solid.md)
to this integrator and API. That extension requires explicit fiber directions and
an activation ramp; it does not infer them from the exam.
