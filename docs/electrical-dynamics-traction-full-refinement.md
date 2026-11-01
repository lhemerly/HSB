# Informed full-interval loaded-slab refinement

The [original 0.12-second traction test](electrical-dynamics-traction-plan.md#initial-result-temporal-check-failed) failed its displacement refinement check. A separate [0.04-second test](electrical-dynamics-traction-refinement.md) passed with finer time steps. Before inspecting any additional output, retain the same mesh, activation, mechanical parameters, surface traction, clamp and solver tolerances, and compare `dt = 0.0005`, `0.00025` and `0.000125 s` over the **full 0.12 s**. Record every 0.01 s; use 240, 480 and 960 steps and save every 20, 40 and 80 steps, respectively.

The latter two exceed the runner's default conservative cumulative cell-application reservation. Explicitly opt into a `60,000,000,000` maximum reservation for all three; a hard 120-second cooperative execution deadline and other limits still apply. The estimate reserves worst-case solver work and is not actual operation count or a time guarantee. Retain failed runs and timeouts; no runtime failure is evidence of solver correctness.

First require the existing independent common-frame force, tension, energy-identity and field checks. Compare displacement and velocity vectors at **every node** and every common output time, not just three selected probes. For each field, report the maximum Euclidean medium–coarse and fine–medium differences. Require fine–medium to be smaller than medium–coarse and at most `5e-7 m` for displacement and `0.002 m/s` for velocity. These informed bounds are synthetic numerical sensitivity checks, not a theoretical error bound. Retain the original failed check and report all failures even if this finer study passes. The earliest fine steps must still satisfy the configured force and energy limits; clinical validation, spatial convergence, external-solver comparison and electromechanical feedback remain open. The electrical run ends at 0.02 s; beyond it the model assumes no reactivation.

## Informed force-tolerance control

After observing the three-grid results, repeat the finest 0.12-second configuration with absolute force tolerance tightened from `1e-12 N` to `1e-14 N`; keep all other inputs and work limits unchanged. Independently audit every saved frame with force reconstruction, requiring at most twice the tighter tolerance, and check each logged step's force and energy limits. Compare every node and common frame against the original finest run: require displacement difference at most `5e-8 m` and velocity difference at most `0.0002 m/s`, one tenth of the informed grid-sensitivity limits. A passing control only bounds sensitivity to this tolerance change in this case; retain any rejection, timeout, or failure.

## Three-grid result

All three runs completed. The independent common-frame force and energy-identity audit passed; maximum reconstructed free-force norms were `3.59e-16`, `7.98e-17`, and `8.49e-13 N` for the 240-, 480- and 960-step runs. The three-probe fine–medium maximum displacement difference was `3.464e-7 m`, below the medium–coarse difference of `1.390e-6 m`.

Across **all 625 nodes** and 13 common output times, the displacement maxima were `1.390e-6 m` for medium–coarse and `3.469e-7 m` for fine–medium; the latter passed the predeclared `5e-7 m` bound. Velocity maxima were `1.267e-3 m/s` and `3.682e-4 m/s`, respectively; the latter passed the `0.002 m/s` bound. A deliberately modified displacement was rejected even after its frame hash was updated. The 960-step case without an explicit raised reservation was rejected by the default work limit and produced no output directory.

This is an informed synthetic full-interval time-step sensitivity check at selected output times, not an error estimate or resolution of the original coarser-grid failure. It does not validate unsampled times, spatial convergence, pressure coupling, the activation model, another solver, or clinical predictions.

## Force-tolerance control result

The tightened `1e-14 N` run completed and passed the independent single-run audit; its maximum reconstructed saved-frame free-force norm was `2.26e-17 N`. Across all nodes and saved times, maximum displacement difference from the original finest run was `8.22e-12 m`, and maximum velocity difference was `3.37e-9 m/s`, both below their declared bounds. This informed control reduces concern that the stated force tolerance dominates this particular observed comparison; it does not establish accuracy at other settings or between saved times. Hashes and the recorded failed controls are in the [evidence record](evidence/electrical-dynamics-traction-full-refinement.json).

## Reproduce

Build `hemo-sim`, create the electrical input using [the electrical runner](electrical-cli.md), and use new paths. This snippet creates all four configurations; `/tmp/traction-full-configs` must not already exist:

```sh
python3 - <<'PY'
import json
from pathlib import Path
c = json.loads(Path('examples/electrical/br77-traction-dynamics.json').read_text())
c['maximum_total_cell_applications'] = 60_000_000_000
out = Path('/tmp/traction-full-configs'); out.mkdir()
for name, dt, steps, cadence, force in [
    ('coarse', .0005, 240, 20, 1e-12), ('medium', .00025, 480, 40, 1e-12),
    ('fine', .000125, 960, 80, 1e-12), ('force-control', .000125, 960, 80, 1e-14),
]:
    (out / (name + '.json')).write_text(json.dumps(dict(c, dt_s=dt, steps=steps, save_every_steps=cadence, absolute_force_tolerance_n=force), indent=2) + '\n')
PY
for name in coarse medium fine force-control; do
  ./target/release/hemo-sim electrical-dynamics --mesh examples/electrical/br77-slab-r2.vtu \
    --electrical-run /private/path/electrical-run --config /tmp/traction-full-configs/$name.json \
    --output /tmp/traction-full-$name-run || break
done
python3 scripts/audit_electrical_dynamics_demo.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/traction-full-coarse-run /tmp/traction-full-medium-run /tmp/traction-full-fine-run
python3 scripts/compare_electrical_dynamics_full_fields.py \
  /tmp/traction-full-coarse-run /tmp/traction-full-medium-run /tmp/traction-full-fine-run
python3 scripts/audit_electrical_dynamics_demo.py examples/electrical/br77-slab-r2.vtu \
  /private/path/electrical-run /tmp/traction-full-force-control-run
python3 scripts/compare_electrical_dynamics_force_tolerance.py \
  /tmp/traction-full-fine-run /tmp/traction-full-force-control-run
```

The independent audits and comparisons require Python 3 and NumPy; the simulation runner is Rust. Faster or slower machines may encounter the cooperative 120-second computation deadline.
