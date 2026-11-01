# One-second native LV inflation plan

Declared before running extended inflation on November 1, 2026.

Extend the reproduced pinned NeoHookean/ST91 LV through its complete linear
pressure ramp: zero to 1,000 Pa at one second. Preserve mesh, base constraints,
follower loading, E=10,000 Pa, nu=0.483333, density=1,000 kg/m^3, solver/model
choices and original numerical tolerances. Retain the pinned original inputs
separately from the effective XML/pressure table. This is a modified-duration
experiment, not the unchanged five-step upstream regression.

Run dt=0.01, 0.005 and 0.0025 s (100, 200 and 400 steps). Save results at the
same twenty times, 0.05 through 1.00 s. Keep the native process limits of 90 CPU
seconds, 120 wall seconds, 8 GiB address space and 128 MiB per file. A resource
failure is a retained failure, not completion. Use separate new output folders.

Predeclared checks:

- All original inputs match the bundled manifest. All effective input bytes,
  native outputs, source/build/run records and logs retain their identities.
- Every native step is present in the nonlinear iteration log. The final
  iteration has at least three iterations and a finite printed
  `min(Ri/R1, Ri/R0) < 1e-9`. No linear-solver failure warnings are allowed.
  The strict printed comparison avoids accepting a rounded value at the limit.
  This follows pinned `Integrator.cpp`/`output.cpp`; the solver can otherwise
  mark an equation done merely at its ten-iteration cap.
- All twenty frames retain exact coordinates and the declared native local
  tetrahedron ordering, have finite displacement, velocity and Cauchy stress,
  and have the expected actual `TimeValue` under relative tolerance 1e-12.
- Independently reconstructed element deformation determinants are positive
  on every saved frame. This is a sanity check, not independent stress or
  momentum validation.
- The dt=0.01 default experiment's 0.05 s frame also passes every unchanged
  upstream reference field/time gate. A new comparator must distinguish its
  effective XML from the original regression instead of reclassifying it as
  the unchanged case.
- For displacement, velocity and Cauchy stress, compute L2 differences over all
  nodes/components and twenty shared times. Normalize by the finest trace's
  L2 norm. The medium/fine difference must be <=0.70 times the coarse/medium
  difference. Medium/fine normalized differences must be <=2% displacement,
  <=5% velocity and <=5% Cauchy stress. Preserve any failure without loosening
  these bounds after execution.

After the baseline, prepare separate bounded experiments ending at 500 Pa
with E=10,000 Pa and at 1,000 Pa with E=20,000 Pa. Use dt=0.01 for these
demonstrations. Observe their endpoint/maximum displacement and require the
same run-integrity, residual, time and positive-Jacobian checks. These are
sensitivity examples; they receive no independent accuracy or patient claim.
Record whether their displacement is smaller than the baseline rather than
assuming a quantitative law for finite-strain dynamics.

Deliver a Rust `inflate-lv` feature using the existing native launch and an
offline twenty-frame view. Accept only the pinned idealized geometry and
bounded pressure/stiffness/time-step controls. Explicitly convert requested
Pa values into the upstream CGS inputs. Process completion and the separate
temporal study remain distinct acceptance states.

One-second inflation still omits contraction, anisotropic/active tissue,
valves and circulation coupling. It is not a cardiac cycle, patient model or
medical validation. Spatial convergence, independent force/stress checks and
patient-specific provenance remain required work.

## Original outcome and finer follow-up

The first wrapper receipt failed on fixed-width log spacing after the native
100-step solve completed. Its data remain retained as a failed wrapper attempt.
The corrected wrapper and independent log reader accept all original native
steps under unchanged residual limits.

All three 0.01/0.005/0.0025 s runs then completed, including all residual,
identity, time and positive-Jacobian checks. The temporal study **fails**:
medium/fine normalized differences are 0.630% displacement, 39.067% velocity
and 0.562% Cauchy stress, but reduction ratios are 0.969, 1.497 and 1.155.
Thus all reduction gates fail and velocity also fails its 5% difference limit.
These failures remain unchanged.

Per-frame differences occur throughout the ramp; the last frame contributes
only about 3.6% of the velocity difference's squared norm. Pinned
`FourierInterpolation::evaluate_internal` clamps the ramp to its endpoints
when `Ramp_function=true`, so periodic endpoint wrapping is not a supported
explanation. The physical/numerical cause is not yet isolated.

Before the added finer run, declare a follow-up on dt=0.005/0.0025/0.00125 s.
Reuse the first two grids and execute 800 steps on the new grid under the same
CPU/wall/memory limits. Keep the same twenty shared output times, all input/
residual/geometry checks, <=0.70 reduction ratios and 2%/5%/5% fine-difference
limits. No material, loading, damping or numerical tolerance changes. The
original temporal failure stays failed even if a finer follow-up passes.
