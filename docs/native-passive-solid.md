# Image-derived passive finite-strain solids

Current source adds an explicit isotropic neo-Hookean/ST91 material to the
existing native static-solid adapter. It reuses separately installed
svMultiPhysics. Mesh correspondence, source snapshots, caller review, process
budgets, cancellation, ownership and artifact downloads keep their existing
contracts. The [v25 local research archive](linux-preview.md) includes this extension,
its complete CT setup and independent verification scripts; v24 predates it.

In the `heart-anatomy-solid-setup-v1` JSON, select:

```json
{
  "constitutive_model": "neo_hookean_st91",
  "young_modulus_pa": 100000,
  "poisson_ratio": 0.3
}
```

This fragment is not a full setup. The complete
[CT numerical-control example](../examples/native-solid/ct-myocardium-passive-setup.json)
includes assumptions, boundary selectors and research acknowledgment. It uses
1,000 Pa internal pressure on the supplied LV blood-pool interface and clamps
every other surface. Those supports and material values are artificial research
assumptions, not physiological fixation or fitted tissue properties.

Pressure must be explicit:

```json
{
  "selection": { "type": "surface_interface", "adjacent_label": 46 },
  "condition": { "type": "follower_pressure", "pressure_pa": 1000 }
}
```

Positive pressure acts inward on the current, deformed surface, using its current
normal and area. Negative pressure is permitted as outward tensile loading for
numerical controls. Normal traction from a linear setup is not silently converted
to finite-strain pressure: incompatible model/load combinations reject. Omitting
`constitutive_model` preserves linear elasticity and its existing `normal_traction`.

Prepared nonlinear cases use `heart-native-neo-hookean-solid-case-v1`. The Rust
runner selects native `struct`, `neoHookean`, `ST91` and explicit follower loads.
It requests up to 32 nonlinear iterations per static pseudo-step and keeps the
existing bounded execution profiles. PETSc and native process completion remain
distinct from independent numerical acceptance. The API retains
`completed_unvalidated`; the model/run routes and settings are unchanged.

The stored energy density is

\[
W(F)=\frac{\mu}{2}\left(J^{-2/3}\operatorname{tr}(F^TF)-3\right)
 +\frac{\kappa}{4}\left(J^2-1-2\log J\right),
\]

with \(J=\det F>0\), \(\mu=E/[2(1+\nu)]\) and
\(\kappa=E/[3(1-2\nu)]\). This matches the pinned native implementation's split
neo-Hookean material and ST91 penalty. See the
[upstream formulation](https://simvascular.github.io/documentation/multi_physics.html).
This adapter uses displacement-based linear tetrahedra. Nearly incompressible
settings can lock; the native mixed formulation is not selected by this profile.

The supplied imaged geometry is the caller's asserted stress-free reference.
The adapter does not estimate prestress or an unloaded state, infer fibers,
identify tissue properties, couple blood flow or simulate electrical activation.
Density remains zero and both output frames are static pseudo-steps. This feature
does not yet provide physiological heart contraction or clinical prediction.

The subsequent [transient source option](native-transient-solid.md) adds explicitly
declared density, physical time and pressure ramps to the same API. This document
and its original audits describe the massless static profile.

## Reproduce the numerical checks

The development acceptance script runs hydrostatic tension, uniaxial tension,
uniaxial compression and larger uniaxial tension on 2/4/8-division cubes:

```sh
python3 scripts/run_native_passive_acceptance.py \
  --heart /path/to/current/hemo-sim \
  --native-config /private/native-runtime.json \
  --output /private/new-passive-controls
```

It compares both native frames with homogeneous finite-strain equilibrium and
independently reassembles first Piola stress, nodal forces and deformed-surface
pressure loads. The controls include nonzero lateral deformation, not only a
volumetric material response. They exercise three discretizations but are exact
affine patches, so they are not a convergence study for anatomical geometry.

`scripts/audit_native_passive_solid.py` checks arbitrary completed nonlinear
cases under the [finite-strain protocol](evidence/native-passive-solid-balance-protocol.json).
It reports stored energy, positive deformation Jacobians, free-node residuals,
support reactions, constraints and repeatability. The linear identity `2U=f.u`
does not apply to this nonlinear/follower-load problem and is not used. The linear
audit and its original gates are unchanged. Development auditors use NumPy;
model preparation and execution remain Rust plus the external native solver.

## Observed results

All [12 analytical controls](evidence/native-passive-analytical-acceptance.json)
pass. The largest displacement-component error is `1.20e-13 m`; these exact
affine patches verify material/load implementation and are not a patient accuracy
estimate or anatomical convergence study.

The [corrected CT API control](evidence/native-passive-ct-api.json) reuses the
previously verified public CT reconstruction and immutable correction, then
creates a fresh anatomy assessment, owned mesh, model and native trial. It has
189,596 vertices and 763,223 tetrahedra. The CPU native solve completes in
161.59 seconds. At 1,000 Pa follower pressure, maximum displacement is about
0.09765 mm and deformed relative Jacobians span 0.96092 to 1.04200. Independent
finite-strain force/constraint/reaction checks pass for both static frames;
100,223 pressure facets match the supplied label-46 interface exactly. All 67
artifacts (508,517,199 bytes) pass size/hash checks after API restart, and foreign
ownership rejects. Inference is not rerun in this continuation control.

The API status remains `completed_unvalidated`. Anatomical accuracy, physiological
loading and reference configuration, tissue identification, anisotropy, mesh
convergence, full dynamics, network deployment and GPU execution are not established
by this control. Existing failed research benchmarks retain their original status.

## Mixed formulation follow-up

A [direct native mixed-equation preflight](evidence/native-passive-mixed-preflight.json)
is unaccepted. Replacing `struct` with `ustruct`, adding stabilization and trying
zero or positive density does not produce admissible results on a tiny cube:
GAMG aborts; the LU controls return success but contain non-finite fields. The
independent decoder rejects those fields. Native completion alone is insufficient.

The pinned stabilization computes wave speed and coefficients using density and
its reciprocal. Supporting this mixed velocity/pressure formulation needs a
separate density, time-integration, pressure/stabilization and boundary contract.
The current massless static adapter therefore keeps its explicit displacement
formulation. The separately verified [mixed active-LV benchmark](active-lv-benchmark.md)
retains its existing scoped results; patient-image mixed mechanics remains open.
