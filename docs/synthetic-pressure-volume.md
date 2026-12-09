# Sampled pressure-volume work in the synthetic circuit

The 0D solver exposes a bounded, compensated trapezoidal integral of
`-(p - p_ref) dV` in joules. The path follows the supplied samples and is not
artificially closed. It returns its time interval, sample count, pressure
reference and endpoint volume difference. The quantity is signed; changing
the reference by `d` changes an open-path result by `d * (V_end - V_start)`.
It is a model observable, not a validated measure of myocardial metabolic or
clinical pumping work. A sampled path provides no automatic quadrature-error
bound or guarantee of periodicity.

The `hemo-research sensitivity` command can calculate this observable for an
explicitly selected compartment using `sampled_pressure_volume_work` and a
required `pressure_reference_pa`. It reconstructs pressure from that
scenario's model and the recorded final-cycle volumes, checks the declared
sample grid, and reports each paired volume mismatch and sample count. A failed
run cannot supply the observable, and an incomplete comparison cannot supply a
paired envelope. For example, with an existing verified bundle:

```sh
hemo-research sensitivity BUNDLE_DIR examples/synthetic-circuit-pressure-volume.json OUTPUT.json
```

The output must not exist and must be outside the bundle. The supplied example
selects left and right ventricular indices 0 and 4 with reference 0 Pa; these
indices have that meaning only in the example's circuit topology. The cycle
interval comes from the bundle's manifest and report. The pressure datum is the
model's datum and cannot be assumed to be an absolute physical pressure.

The [predeclared audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/synthetic-pressure-volume-plan.md) used the existing
nine-scenario synthetic pulmonary/RV grid, with three shunt states and two
chambers each. All **54** combinations passed the implementation reconstruction,
standard/refined integration, 100/200-sample comparison, reference-step
refinement and RK4 agreement gates. The largest sampling comparison used 35.7%
of its allowed `1e-4 J + 1%` difference; the largest endpoint volume mismatch
was `5.80e-12 m³`. At the illustrative `p4_r1` scenario, baseline LV/RV values
were approximately 0.947/0.460 J; partial restriction gave 0.963/0.438 J and
closure 0.967/0.427 J. These values describe only this particular abstract
circuit and should not be used to rank treatments.

The saved RK4 runs start from the same previously computed state after 498
cycles, and both reference steps are evaluated at the same 200 samples per
cycle. The coarser quadrature uses every second saved sample; it is not an
independent integration. No new patient data, validation cohort, or 3D work was
used. The available checks therefore do not establish long-term equilibration,
between-sample accuracy, patient validity, or a clinical benefit.

The [machine-readable audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/synthetic-pressure-volume-audit.json)
contains every row, thresholds as normalized fractions, commands and hashes.
It verifies the prior bundle/source/reference hashes and saved prior audit;
that check is integrity evidence, not external authentication. The full local
archive is `data/synthetic-pressure-volume-v1` and includes the exact analysis
executable, source snapshots and comparison outputs. Its audit SHA-256 is
`13516557294bba3caa5764d8ed6b5e2e6210a00abe40ee8c6ad18b0549b06d53`.
The audit took 4.84 s and its child processes peaked at 32,280 KiB RSS. Rust
1.88 and the current toolchain passed the focused solver and research tests;
current-toolchain Clippy passed for both packages' targets.
