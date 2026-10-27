# Halfway pressure-link experiment

Evaluate a research-only halfway anti-bounce-back pressure rule on the four
previously used oblique channels, with the same physical wall geometry and
fixed acceptance gates as the [link-wise interpolation experiment](pressure-oblique-link-closure-plan.md).
This is motivated by the link rule described in [zvCFD's boundary documentation](https://zvcfd.readthedocs.io/en/latest/spec/boundary_conditions.html#pressure-outlets-on-caps-patch-links).
It is an independent implementation of the stated equation, not a replay of
zvCFD: our solver uses BGK, interpolated walls and per-cell mass corrections,
whereas that documentation describes TRT and halfway walls. We make no claim of
the documented TRT relaxation-independence for this variant.

For every previously inventoried cap-first link, set the incoming deviation
population to `-g*_opposite(x) + 2 E+(rho_cap, u(x))`, where `E+` is the even
part of the existing weakly compressible equilibrium in deviation form,
`g*` is the prior post-collision state and `u(x)` is its local fluid velocity.
The rule treats all cap intersections as half a link from the fluid center,
including the wall-adjacent links; record the true fractions but do not claim
pressure enforcement at the geometric cap. Retain the prior f64 arithmetic,
initialization, wall interpolation, per-cell wall and collision rest
corrections, and f32-rounded target density. Measure cap flux from the actual
incoming and outgoing populations.

Before looking at results, retain the earlier four cases N=8 1x and N=16
1x/2x/4x and the original <=5% velocity, <=10% pressure and each port flow,
<=1% transverse, <=2% nonincreasing N=16 timestep differences, <=1e-8
unsubtracted mass residual and net wall/collision source, and <=1e-12 local
balance gates. Stop at every-step nonfinite or nonpositive physical populations
or Mach >0.15. Missing final metrics fail their gates. Only if all gates pass,
plan separate aligned and finer-grid challenges before promotion. Independently
reconstruct the first and terminal updates on all four 3D planes, ledger,
reference metrics and inventory; preserve stopped states and failed attempts.
Use one BLAS thread, <=180 s and 2 GiB per run, <=20 MiB retained, and >=8 MiB
free workspace. The trial is synthetic and does not establish anatomical,
GPU, patient or clinical validation.
