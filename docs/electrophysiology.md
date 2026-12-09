# Experimental electrical activation

The [electrical mesh runner](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-cli.md) exposes the experimental BR77 tissue model for bounded serial VTU inputs and synthetic examples. It does not provide a validated human model or external-solver comparison.

`hemo-electrophysiology` provides CPU reaction–diffusion models on the
existing immutable tetrahedral mesh, including experimental
[Beeler–Reuter mammalian tissue](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/beeler-reuter-tissue-plan.md). These are
**research models**, not validated patient-specific simulation or software for
medical decisions. The reduced FitzHugh–Nagumo tissue model uses dimensionless
voltage and recovery; Beeler–Reuter voltage uses millivolts, with cell kinetics
in milliseconds and the tissue clock in seconds. The [initial tissue spatial
study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/beeler-reuter-spatial-plan.md) and a volume-preserving projection
follow-up both failed their far-face point gates, while a separate finer study
passed; an [independent CEPS comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/ceps-br77-comparison.md) remains unrun.

## Equations and inputs

For normalized voltage `u` and recovery `w`, the optional FitzHugh–Nagumo
reaction and caller-supplied nodal stimulus rate are

```text
du/dt = div(D grad u) + rate*(u - u^3/3 - w) + stimulus_per_s
dw/dt = rate*epsilon*(u + a - b*w)
D = D_transverse I + (D_longitudinal - D_transverse) f ⊗ f
```

The caller supplies strictly positive effective diffusivities in m²/s and a
unit reference fiber `f` for every tetrahedron, or an exactly symmetric
positive-definite effective diffusion tensor for each tetrahedron, the reaction parameters,
initial fields, normalized threshold and a nodal stimulus held constant for
each step. Disabling the reaction gives a diffusion-only verification path.
There are no implicit anatomical fibers or clinical defaults. This is a
reduced monodomain-like reaction–diffusion equation, not a complete physical
monodomain formulation with calibrated membrane capacitance and ionic models.

The discretization uses linear tetrahedral finite elements, mass lumping,
homogeneous no-flux boundaries and forward Euler. The model computes a
conservative Gershgorin bound for the **diffusion-only** explicit step and
rejects larger steps. It does not establish reaction stability: callers must
choose and refine a suitable step for their kinetics and stimulus. Work and
mesh limits, finite input checks, cooperative cancellation and model-bound
state checks apply. An attempted step returns a new state, so rejection or
cancellation does not alter the input state. An upward threshold crossing is
linearly interpolated within a step. The default state records only the first
crossing. An opt-in repeating state re-arms a node only after voltage falls to
a caller-supplied reset level below threshold, and accepts another crossing
only after a caller-supplied refractory interval. It preserves the first and
latest accepted times and a count; it does not retain the complete event
history. A crossing during the refractory interval is ignored and disarms the
node until another reset. Crossings between sampled endpoints are not detected.

`cell_tension_pa` forms a caller-scaled sine-squared pulse after each node's
latest accepted activation and averages the four nodal pulses per reference cell. Its
output follows the mesh cell ordering expected by
`hemo_mechanics::hyperelastic::active::Field`. It is a prescribed heuristic
bridge, not calcium dynamics, electromechanical feedback, a validated
excitation–contraction law or a claim of clinical contractility.
An accepted new activation replaces any previous pulse rather than summing
overlapping pulses. The inputs and refractory interval require caller choice.

## Reusable one-way coupled trial

Enable `hemo-coupling`'s `p2-fsi-electrical-circulation` feature to use
`tetra_p2_electrical_circulation::trial`. It advances electrical state over
bounded substeps with a constant nodal stimulus, converts the endpoint
activation to cell tension and trials the active wall, fluid and 0D/1D
circulation together. The returned candidate can be inspected and committed;
rejection or cancellation leaves all supplied old states unchanged. For a
subsequent step, rebind the fluid to the committed endpoint model as required
by the underlying FSI interface.

The electrical and solid models must share the exact reference-mesh object;
clocks and prior cell tensions must agree. The caller must retain consistent
pulse parameters across steps: this transient interface does not bind options
to checkpoint provenance. The electrical cell-work budget covers the
substep diffusion passes and two tension projections, excluding model
construction, nodal work and separately bounded FSI/circulation work. The
caller remains responsible for reaction stability and time-step refinement.
The endpoint tension is held fixed during pressure matching; there is no
feedback from deformation to the electrical model, owned multi-step runner,
or electrical checkpoint support.

## Verification and limits

Run `cargo test -p hemo-electrophysiology --locked -- --nocapture`. The
focused tests and their historical source hashes are recorded in the
[verification receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/electrophysiology-research.json). They include:

- A hand-computed anisotropic single-tetrahedron diffusion update and
  mass-lumped conservation, plus invalid-input and cancellation checks.
- A uniform reaction trajectory compared with an independently implemented
  fine-step RK4 solution; halving the Euler step reduces the error.
- A manufactured no-flux solution `u = cos(pi*x) exp(-0.1*pi²*t)` on
  successively refined unit cubes. The observed weighted L2 errors for 4, 8
  and 16 cells per side were `5.175e-3`, `1.746e-3` and `4.507e-4`; time
  step was refined along with the mesh, so this does not separate spatial
  and temporal orders.
- A second manufactured solution exercises reaction and diffusion together,
  using a prescribed source and a nonzero analytic recovery field. Its
  combined voltage/recovery errors on the same grids were `5.188e-3`,
  `1.752e-3` and `4.520e-4`; this likewise refines time and space together.
- A local stimulus in a synthetic unit cube, with threshold crossings near
  the source at `0.0117 s` and at the far face at `1.0560 s`. A preliminary
  one-second observation ended before far-face activation; the final test uses
  two seconds. These parameters are numerical test values, not heart tissue.
- A uniform activation-to-tension example passed the generated field into the
  existing finite-strain mechanics evaluator and checked the resulting force.
- A separate synthetic integration test supplies an electrically generated
  endpoint tension to the matching-interface finite-strain FSI and 0D/1D
  circulation trial. The electrical and FSI endpoint clocks match; the
  active result differs from the zero-tension control and the existing
  pressure, volume and transactional checks pass. This is caller-orchestrated
  one-way input for one step, not a coupled electromechanical solver.
- The feature-gated reusable trial matched that manually assembled first
  step and continued through a second synthetic step. It rejected mismatched
  meshes, clocks and prior tension, exhausted work budgets and cancellation,
  with the original states unchanged. The
  [coupling receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/electrical-fsi-wrapper.json) binds these checks
  to their tested source and logs. This is not a full cardiac cycle or an
  independent physical validation.
- Repeated synthetic pulses exercise threshold reset, refractory rejection,
  threshold-noise handling and a second tension pulse. A separate synthetic
  excitable-cube trial applied stimuli two seconds apart; the second wave
  reached the near face at `2.0121 s` and the far face at `3.1782 s`. These
  tests do not establish physiological repolarization or refractory behavior.

The [FDA verification catalog](https://www.fda.gov/medical-devices/regulatory-science-tools-catalog/verification-test-problems-cardiac-electrophysiology-modeling-software)
describes manufactured test problems for cardiac electrophysiology models;
the [Niederer et al. benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC3263775/)
provides an independently developed multi-solver comparison. A
[3D FDA exact-solution test](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fda-monodomain-3d-plan.md#observed-result)
passes its declared combined space/time refinement gates using a test-harness
cell model. A [separated refinement study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fda-monodomain-refinement-plan.md#observed-results)
passed its predeclared voltage spatial-rate and temporal-difference checks; the
fixed time step and limited meshes do not establish a limiting asymptotic
order. The isolated historical Beeler–Reuter cell is not a clinically validated human
ionic model. The Niederer multi-solver benchmark has not been reproduced. Further work includes verified ionic kinetics, separate space/time
studies of propagation, physiological
repolarization, realistic tissue and fibers, coupled electromechanics,
reference-solver agreement and patient-specific/clinical validation.
