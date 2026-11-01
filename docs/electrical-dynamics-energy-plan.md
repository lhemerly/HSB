# Dynamic slab energy: informed follow-up

The original slab study used a `1e-13 J` absolute energy floor. Its absolute floor exceeds the final energy and net work, even though transient energies can be much larger. Consequently the original energy acceptance alone is weak evidence, especially near initialization and the end of the run. The earlier results are retained in [the original study](electrical-dynamics-plan.md).

Using those already-observed diagnostics to inform this follow-up, set relative energy acceptance to `0.01` and the absolute floor to `1e-21 J`; keep the original force tolerance and mechanical parameters. This is an informed engineering check, not a blind benchmark. Run the original coarse, medium and fine time grids to 0.12 s with common output times, and repeat the numerical and trace checks in the original audit. Require all three to complete under the new limits, and retain any failure. As a rejection control, use zero relative and absolute energy limits on the same medium case and require rejection; zero error is not a practical acceptance criterion.

Separately run the medium time step for 100 steps, saving all 101 states. Independently reassemble lumped kinetic energy, passive Miehe energy, and active nodal forces at each state. Reconstruct each step's endpoint-trapezoidal active work from adjacent displacements and forces and compare to diagnostics. Check every saved state and its force balance, and compare the summed reconstructed work and final energy with the logged net energy residual. Predeclare tolerances of `2e-20 J` absolute plus `1e-7` relative for reconstructed energies and `1e-22 J` absolute plus `1e-7` relative for per-step work. The absolute energy allowance accounts for cancellation when extracting small strain energy from finite-precision deformation gradients; it does not establish physical correctness. Require the reconstructed free-force norm to stay below `2e-12 N`. The independent reassembly verifies equations and logged fields on this one synthetic case, not independent solver agreement or clinical validity.

## Observed results

All three 0.12 s runs completed with the tightened limits. The original independent frame, force, time-grid and displacement audit passed again; maximum medium–coarse and fine–medium probe differences were unchanged at `1.181e-7 m` and `1.049e-7 m`. The zero-tolerance control was rejected by energy acceptance before producing an output directory.

For the 100-step all-frame run, the independent reconstruction passed at every step. Its largest free-force norm was `1.233e-13 N`. Maximum differences from logged kinetic energy, passive strain energy and step active work were `4.04e-27 J`, `5.59e-22 J` and `1.17e-25 J`, respectively. At 0.1 s it reconstructed `6.572135e-12 J` of total stored and kinetic energy and `6.572320e-12 J` of cumulative active work, for a `-1.843155e-16 J` cumulative residual. The summed recorded residual was `-1.843156e-16 J`. Modifying a logged kinetic energy and updating its receipt hash caused the independent audit to reject that step. These are numerical consistency checks, not an independent physiological or solver validation. The electrical result still ends at 0.02 s and the run assumes no subsequent activations.

The [evidence record](evidence/electrical-dynamics-energy.json) contains input, runner and output hashes. The example now uses the tighter limits; they were selected after inspecting prior results, so passing them is not a blind prediction. The absolute comparison allowance in the all-frame audit can dominate tiny initial energies.

## Reproduce

Create the electrical run using [the electrical runner](electrical-cli.md), build `hemo-sim`, and use the example configuration. Save copies with the three `(dt_s, steps, save_every_steps)` combinations `(0.002, 60, 5)`, `(0.001, 120, 10)` and `(0.0005, 240, 20)` and run each with `electrical-dynamics`, using separate output directories. Run the [original audit](electrical-dynamics-plan.md#observed-result) against those three directories. For the all-frame experiment, copy the example and set `steps` to `100` and `save_every_steps` to `1`, retaining `dt_s = 0.001` and the example's energy limits. Run it in a fourth new output directory and execute:

```sh
python3 scripts/audit_electrical_dynamics_energy.py \
  examples/electrical/br77-slab-r2.vtu /private/path/electrical-run \
  /private/path/all-frame-run
```

For the negative control, set both energy acceptance values to zero in another copy and require the runner to fail without creating its output directory. These scripts require Python and NumPy; the simulation runner is Rust.

The independent energy audit requires NumPy with at least a 63-bit `longdouble` mantissa for its extended-precision strain-energy reconstruction. The Rust simulation runner has no NumPy dependency.
