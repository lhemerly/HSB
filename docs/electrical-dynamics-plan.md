# Activation-driven dynamic slab: synthetic check

Before examining the new dynamic output, run the existing 625-node, 2,304-tetrahedron BR77 slab activation result into the finite-strain dynamic solid on the identical mesh. Use the included illustrative material, density, uniform fiber, fixed x=0 face, zero external loads and a 0.1-second prescribed sine-squared tension pulse. Continue to 0.12 seconds under an explicit **assumption** that there are no later activations: the electrical run ends at 0.02 seconds, so the remainder is not observed electrical behavior.

Run time steps 0.002, 0.001 and 0.0005 seconds, retaining common output times every 0.01 seconds. Require every dynamic step to satisfy its explicit force and trapezoidal energy-residual acceptance limits. At each saved frame independently reconstruct the mesh, tension, lumped mass and finite-strain internal force; require the unconstrained dynamic force residual to be at most twice the configured `1e-12 N` tolerance, and fixed displacements, velocities and accelerations to remain zero. Verify field and collection hashes and check the recorded energy balances. For all three common probes and output times, compare displacements; require the maximum fine-versus-medium difference to be smaller than medium-versus-coarse. Retain failed runs and report both differences. These are informed numerical checks on one synthetic case, not proof of general convergence, electrical–mechanical physiology, a beating heart or clinical validity.

## Observed result

The original run used a 0.1 relative energy limit and `1e-13 J` absolute floor. A later [informed follow-up](electrical-dynamics-energy-plan.md) tightened those limits and checked energy and work independently.

All three runs completed, and the independent reconstruction in `scripts/audit_electrical_dynamics_demo.py` passed the stated checks. The largest reconstructed free-force norms across saved frames were 2.545e-15, 5.186e-16 and 1.366e-16 N for coarse, medium and fine, respectively. The maximum medium-minus-coarse probe displacement difference was 1.181e-7 m; the fine-minus-medium difference was 1.049e-7 m. The latter is smaller, but only modestly, and is not a general convergence guarantee. Every recorded step satisfied the configured force and energy acceptance limits. The medium run's maximum displacement at its three probes was 5.77e-5 m. These figures are specific to the illustrative synthetic inputs.

To reproduce the three runs, build `hemo-sim`, create the electrical run using [its instructions](electrical-cli.md), and run `electrical-dynamics` with the example config for the medium resolution. Copy the example config twice, setting `(dt_s, steps, save_every_steps)` to `(0.002, 60, 5)` and `(0.0005, 240, 20)` for coarse and fine, respectively. Select separate new output directories. Then run:

```sh
python3 scripts/audit_electrical_dynamics_demo.py \
  examples/electrical/br77-slab-r2.vtu /private/path/electrical-run \
  /private/path/coarse-run /private/path/medium-run /private/path/fine-run
```

The audit requires Python 3 and NumPy; the Rust runner does not. It is an independent reassembly of the documented equations, not comparison with an independent cardiac simulation. The electrical simulation ended at 0.02 s; subsequent motion relies on the explicit no-reactivation assumption in the example.
