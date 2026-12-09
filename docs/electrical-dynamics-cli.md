# Experimental activation-driven dynamic mechanics

`hemo-sim electrical-dynamics` runs the existing Rust finite-strain Newmark solid using recorded first activation times and a prescribed tension pulse. It exports motion and per-step diagnostics. This is a one-way synthetic research tool: the included example is an artificial slab, not a heart, and the result is not suitable for diagnosis or treatment. It does not use an external electromechanics solver.

## Run the example

First build the runner and create the synthetic electrical run as described in [the electrical runner](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-cli.md). Then use a new output directory:

```sh
./target/release/hemo-sim electrical-dynamics \
  --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /private/path/electrical-run \
  --config examples/electrical/br77-dynamic-mechanics.json \
  --output /private/path/dynamic-run
```

The example has 625 nodes and 2,304 tetrahedra. It uses illustrative material and density, a fixed slab face, uniform fiber and a 100 Pa prescribed pulse; it is not calibrated physiology. The electrical run stops at 0.02 s, while mechanics continues to 0.12 s. The example explicitly sets `assume_no_reactivation_after_electrical_run` to true: no electrical evolution or subsequent activation is computed past 0.02 s. Without that opt-in, the command rejects a mechanics time beyond the saved electrical run. A single first activation is used; repeated beats are not modeled.

Each accepted step satisfies the configured free-force and energy residual limits. The example uses an informed 1% relative energy limit with a 1e-21 J absolute floor; these values do not establish physical accuracy. The output contains `trace.csv` at requested probes, `diagnostics.csv` for each step, and `frames/*.vtu` with reference geometry and displacement, velocity, acceleration and active tension; `series.pvd` collects the time series. Apply a displacement warp in a suitable viewer to see deformation. The arrays were checked numerically, but rendering has not been visually verified. `run.json` is written last and records hashes, configuration, limits, and the extrapolation assumption. A write failure can leave an incomplete output directory. Inputs and outputs may contain sensitive geometry; they are not de-identified or an approved patient-data workflow. Hashes identify bytes but do not authenticate them.

The runner verifies the electrical receipt and activation coordinates against the original mesh. The mechanics input uses the electrical mesh scale; mesh units, fiber, material, clamp and provenance are caller assertions. The pulse is heuristic, and there is no follower pressure, two-way circulation loading, damping, reactivation, or feedback. Configuration and computation are bounded, including at most 1,000 steps, 101 frames, 0.5 s simulated time and a 120 s cooperative computation deadline; stricter mesh, output and estimated-work bounds can reject smaller requests. The default cumulative cell-application reservation is 20 billion. A caller may explicitly set `maximum_total_cell_applications` to a positive integer up to 60 billion for more expensive research runs; the chosen bound and conservative reservation appear in the receipt. The limit does not change the per-step solver bounds or the cooperative deadline, and a run may still time out. File I/O is not a hard deadline.

## Optional reference-surface traction

A `surface_traction` object can prescribe a uniform traction vector in pascals on selected undeformed boundary triangles. Copy [the synthetic loaded configuration](../examples/electrical/br77-traction-dynamics.json) and explicitly set `box_min_m`, `box_max_m`, `traction_pa` and a positive `ramp_duration_s`. A triangle is selected only if all three vertices lie in the box; a nonempty selection must load at least one unclamped node. Verify the receipt’s selected face count, reference area and resultant against the intended anatomy. The vector is applied per unit **reference** area and held in a fixed direction, linearly ramped from zero and then held constant. It is not pressure normal to the evolving surface, chamber pressure or a circulation coupling. Incorrect units, selection, direction or mechanical constraints can produce plausible but meaningless motion.

Use the command above with `--config examples/electrical/br77-traction-dynamics.json` and a new output directory. `diagnostics.csv` records both `active_work_j` and `external_work_j` for each step, and `run.json` includes their totals and the selected area and resultant. The configured absolute force tolerance is enforced without an added relative term. The [loaded-slab experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-dynamics-traction-plan.md) independently checked force and work but failed its initial time-step sensitivity gate; an informed [full-interval finer-grid follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-dynamics-traction-full-refinement.md) passes its declared saved-field checks. This configuration is a synthetic research example, not a validated cardiovascular loading case.

A separate [0D pressure replay](circulation-electrical-mechanics-cli.md) or [pressure measurement input](measured-pressure-mechanics-cli.md) can drive a fixed-direction reference traction. Both remain one-way and require explicit, caller-asserted units and phase.

## What was checked

The [synthetic time-step study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-dynamics-plan.md) reconstructed finite-strain forces, lumped inertia, tension and saved fields independently, verified force and energy checks, and compared three time steps. A subsequent [informed energy study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-dynamics-energy-plan.md) tightened acceptance and independently reassembled kinetic energy, passive strain energy and active work at every saved step. It passed the stated checks on that one slab, with only modest improvement on the tested probe difference. It does not establish general convergence, anatomical accuracy, external-solver agreement or clinical validity. More complete heart mechanics, circulation and patient-specific coupling and validation remain open.
