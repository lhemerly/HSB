# Activation-driven solid with prescribed surface traction

This synthetic case tests the existing active finite-strain dynamic solver under a spatially uniform, time-ramped **reference-area traction vector**. It is not follower pressure: neither its direction nor its area changes as the solid deforms. It is not a fluid, chamber or circulation coupling. The slab and activation input are those of the [energy study](electrical-dynamics-energy-plan.md), with no reactivation assumed beyond the 0.02 s electrical input.

Select all boundary triangles wholly within the narrow box around x = 0.006 m, with a 30 Pa vector in the positive x direction. Ramp linearly from zero to full load over 0.02 s and hold it there. The undeformed end area must be `1e-6 m²` and the total full force `[3e-5, 0, 0] N`. Keep the original activation, material, clamp, force tolerance, and informed energy limits. Run coarse, medium and fine time steps `(0.002, 0.001, 0.0005) s` to 0.12 s, writing every 0.01 s. Require finite and accepted steps, independent all-node reconstruction of surface forces, force balance and energy identities at common frames, and a nonzero response relative to the previously recorded unloaded medium run. Compare all three probes on common frames and require the maximum fine–medium displacement difference to be smaller than medium–coarse. Retain failed outputs and checks.

In a separate 100-step medium run save every step. Independently rebuild boundary triangles from tetrahedra, select triangles by the box, calculate their reference areas and distribute constant traction by area/3. Reassemble nodal active and passive forces, inertia, kinetic and passive energy, active work and external endpoint-trapezoidal work at each step. Require area and resultant errors below `1e-16 m²` and `1e-14 N`, free residual below `2e-12 N`, stored-energy agreement within `2e-20 J + 1e-7 relative`, and each work term within `1e-22 J + 1e-7 relative`. Verify recorded step energy identities and limit acceptance. Compare the loaded and unloaded 0.001 s probes and require at least `1e-7 m` maximum displacement difference. The checks concern one synthetic case and are not independent solver or clinical validation.

## Initial result: temporal check failed

All three runs completed, and the independent reconstruction passed the force, geometry, field and energy-identity checks at their common output times. Maximum free residuals were `1.393e-15`, `1.113e-15`, and `3.587e-16 N` for coarse, medium and fine. However, the declared refinement check **failed**: maximum medium–coarse probe displacement difference was `2.715e-6 m`, while fine–medium was larger at `3.007e-6 m`. This outcome is retained; solver completion and small residuals do not imply time convergence.

The all-frame 100-step run passed the independent force, energy and work reassembly. Maximum free residual was `1.530e-15 N`; maximum discrepancies were `6.65e-22 J` in passive energy, `1.81e-25 J` in active work and `3.88e-26 J` in external work. It reconstructed `2.608e-10 J` final energy, `-1.010e-10 J` active work, `3.618e-10 J` external work and a `4.139e-15 J` cumulative energy residual. The largest loaded–unloaded probe difference was `2.014e-5 m`. This demonstrates a response to the imposed reference load but does not resolve the failed time sensitivity. The [informed shorter-interval follow-up](electrical-dynamics-traction-refinement.md) is separate.

After the force-contract correction described in the follow-up, the three original 0.12 s configurations were rerun. Their probe traces were byte-identical to the first runs, and the same refinement gate failed. The corrected all-frame run produced byte-identical probe traces and passed the work audit again. A modified external-work value was rejected by the independent work reconstruction even after the diagnostics hash in the receipt was updated. The [evidence record](evidence/electrical-dynamics-traction.json) captures the corrected runs and failure.

## Reproduce

Build `hemo-sim` and create the electrical input run as in [the electrical runner](electrical-cli.md). The following creates distinct configuration files; `/tmp/traction-configs` must not already exist:

```sh
python3 - <<'PY'
import json
from pathlib import Path
cfg = json.loads(Path('examples/electrical/br77-traction-dynamics.json').read_text())
d = Path('/tmp/traction-configs'); d.mkdir()
for name, dt, steps, save in [
    ('coarse', .002, 60, 5), ('medium', .001, 120, 10), ('fine', .0005, 240, 20),
    ('allframes', .001, 100, 1), ('short-coarse', .0005, 80, 20),
    ('short-medium', .00025, 160, 40), ('short-fine', .000125, 320, 80),
]:
    (d / (name + '.json')).write_text(json.dumps(dict(cfg, dt_s=dt, steps=steps, save_every_steps=save), indent=2) + '\n')
PY
for name in coarse medium fine allframes short-coarse short-medium short-fine; do
  ./target/release/hemo-sim electrical-dynamics --mesh examples/electrical/br77-slab-r2.vtu \
    --electrical-run /private/path/electrical-run --config /tmp/traction-configs/$name.json \
    --output /tmp/traction-$name-run || break
done
python3 scripts/audit_electrical_dynamics_energy.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/traction-allframes-run
# This original full-interval comparison is expected to fail its refinement gate:
python3 scripts/audit_electrical_dynamics_demo.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/traction-coarse-run /tmp/traction-medium-run /tmp/traction-fine-run
# This informed shorter-interval comparison passed on the checked machine:
python3 scripts/audit_electrical_dynamics_demo.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/traction-short-coarse-run /tmp/traction-short-medium-run /tmp/traction-short-fine-run
```

To compare loaded and unloaded runs, make a copy of `br77-dynamic-mechanics.json` with `steps = 100` and `save_every_steps = 1`, run it on the same electrical input in a new directory, then call `python3 scripts/compare_electrical_dynamics_load.py UNLOADED_RUN /tmp/traction-allframes-run`. The audit and comparison scripts require NumPy where imported; the runner does not.

The independent energy audit requires NumPy with at least a 63-bit `longdouble` mantissa for its extended-precision strain-energy reconstruction. The Rust simulation runner has no NumPy dependency.
