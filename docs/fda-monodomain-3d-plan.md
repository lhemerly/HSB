# FDA 3D monodomain verification protocol

This planned numerical verification uses the 3D monodomain problem in section
3.1.3 and the non-physiological cell model in equations 11–12 of the
[FDA instructions](https://www.fda.gov/media/167724/download). It is not
clinical validation or an independent solver run. The `u2` equation contains
`u2^3`; an automated text rendering of the PDF transposed this subscript and
superscript. The printed equation was checked visually on page 4.

Use the unit cube, no-flux boundaries, zero external stimulus, chi = 3,
Cm = 2, beta = -8.6, and conductivity diag(1.1, 1.2, 0.3)/pi².
The effective diffusion passed to Heart is conductivity/(chi*Cm).
Initialize V, u1, u2 and u3 from the FDA problem. Since u3 starts at zero
and its derivative is zero, the harness holds it exactly at zero. Heart has
no native FDA cell model: the harness computes the FDA ionic reaction from
old V/u1/u2, passes its voltage contribution as a nodal rate to the diffusion
step, and advances u1/u2 simultaneously by explicit Euler. These rates are
ionic source terms, not an external stimulus. The numerical coordinate/time
scaling is chosen to make the FDA problem's numeric values correspond to the
solver inputs; the result makes no physical-unit or physiology claim.

Before running, prescribe grids with 6, 12 and 24 cube subdivisions per side,
six tetrahedra per cube, end time 0.05, and respectively 36, 144 and 576 equal
Euler steps. The test must also respect the solver's diffusion bound. At the
endpoint compare each of V, u1 and u2 with the published exact solution using
the nodal mass-lumped L2 norm. Each error must be finite, and each refinement
must reduce every one of the three errors below 60% of its preceding value.
The test refines space and time together; it does not separate the two
convergence orders. Retain the observed errors and any failures; do not adjust
these gates based on the output.

## Observed result

The declared combined-refinement gates passed with Rust 1.95.0 and Rust 1.88.0. The mass-lumped
endpoint L2 errors were:

| Cells per side | Voltage V | Cell variable u1 | Cell variable u2 |
| --- | ---: | ---: | ---: |
| 6 | 4.177631640761e-3 | 1.554737130309e-4 | 1.008157957149e-4 |
| 12 | 1.606691976271e-3 | 6.381892375903e-5 | 3.730116996581e-5 |
| 24 | 5.210081399108e-4 | 2.268504914687e-5 | 1.274880545400e-5 |

Voltage error reduction factors are approximately 2.60 and 3.08. The observed
rates for this combined sequence are below two, so the result does not yet
establish the expected asymptotic convergence order. A [follow-up separated study](fda-monodomain-refinement-plan.md#observed-results)
examines fixed-time-step spatial and fixed-mesh temporal refinements. A separate Python check
substitutes the exact solution and its analytic derivatives into the PDE and
cell equations at four points; its largest absolute residual was 8.882e-16.
That algebraic check is not a numerical convergence test. Run the expensive
study explicitly with

```sh
cargo test -p hemo-electrophysiology --release fda_three_dimensional_monodomain_exact_solution --locked -- --ignored --nocapture
python3 scripts/check_fda_monodomain_3d_exact.py
```

The [verification receipt](evidence/fda-monodomain-3d.json) records the
historical source, commands and test-log hashes for the original run. The PDE solver is Heart's existing mass-lumped P1 diffusion path; ionic
variables and reaction coupling are supplied by the test harness, not a
production ionic-model interface. This single artificial verification case
is not a cardiac propagation benchmark, external solver comparison, patient
validation or evidence of suitability for medical decisions.
