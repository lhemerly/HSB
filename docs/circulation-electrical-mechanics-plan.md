# Synthetic 0D pressure to active solid

Use the included four-chamber example in the existing native svZeroDSolver runner, and the existing BR77 synthetic electrical slab. Apply the saved `pressure:left_ventricle:aortic` field as a prescribed uniform fixed-direction traction on the slab's x = 0.006 m reference face. The mechanical case spans 0.1 s with 0.001 s steps and saves each step. Take source time scale `1 s per source time unit`, offset `0 s`, pressure scale `0.0001 Pa per source pressure unit`, offset `0 Pa`, and direction +x. **All these mappings are illustrative caller assertions:** the published example's numerical units have not been verified. Its first 0.1 source time units are not a calibrated cardiac cycle. The electrical input ends at 0.02 s and later motion assumes no reactivation.

Before inspecting the result, independently read the 0D source CSV, reconstruct every step's transformed, piecewise-linearly interpolated pressure and selected-face force. Require recorded pressure within `1e-10 Pa` and resultant within `1e-14 N`, with no extrapolation. Reconstruct the full saved field's free-force balance, passive/active and inertial forces, kinetic and passive energy, and active and external work at all 101 states; use the [earlier energy-study](electrical-dynamics-energy-plan.md) checks. Require the source case and CSV identities to match their 0D receipt and the mechanical receipt, and the loaded and unloaded traces to differ by at least `1e-7 m` at some probe. Check nonzero initial pressure is applied to the initial acceleration rather than silently omitted. Tampered source and inadequate time coverage must be rejected. Retain failures.

This is one-way replay of output from an existing solver, not closed-loop coupling, moving-surface pressure, a validated heart model, patient-specific computation or medical software. The 0D solve does not observe the solid's motion.

## Observed result

A fresh native svZeroDSolver four-chamber run and the BR77 slab run produced the 100-step mechanics result. Its 32 selected boundary triangles have total reference area `1.0000000000000002e-6 m²`. With the explicitly arbitrary mapping, applied pressure ranged from `3.6086` to `4.0125 Pa`, starting at `3.6086 Pa`. The separate audit reconstructed all interpolated pressures and resultants, then checked all 101 saved states: maximum free-force residual was `2.660e-15 N`, and maximum external-work discrepancy was `6.47e-27 J`. The loaded versus unloaded maximum probe displacement difference was `4.529e-6 m`. A fake-source integration test verifies a nonzero initial load produces the analytical initial acceleration; it also rejects out-of-range time, wrong field or direction, conflicting load modes, and a tampered source CSV. A modified recorded pressure was rejected by the independent audit even after updating its recorded hash. Separate real-source controls rejected a changed CSV and an out-of-range source-time mapping before creating output directories. The [evidence record](evidence/circulation-electrical-mechanics.json) pins the synthetic inputs and outputs.

To reproduce, run the four-chamber solver and electrical slab using [the workflow instructions](circulation-electrical-mechanics-cli.md), then run:

```sh
python3 scripts/audit_electrical_dynamics_energy.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /private/path/loaded-solid-run /private/path/four-chamber-run
```

For the unloaded control, copy `br77-dynamic-mechanics.json`, set `steps` to `100` and `save_every_steps` to `1`, run the same electrical input without a traction or 0D run, and use `python3 scripts/compare_electrical_dynamics_load.py UNLOADED_RUN LOADED_RUN`. The scripts require Python 3 and NumPy where imported; the simulation runner is Rust. The example's time and pressure transformations were chosen only to exercise the software and have no established physical meaning.

The independent energy audit requires NumPy with at least a 63-bit `longdouble` mantissa for its extended-precision strain-energy reconstruction. The Rust simulation runner has no NumPy dependency.
