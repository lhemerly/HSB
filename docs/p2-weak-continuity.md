# Optional P2 weak-continuity acceptance

`tetra_p2::Options::weak_continuity` can request a row-wise acceptance check
on each solved endpoint velocity. For pressure-test row `i`, it requires
`abs(residual_i) <= absolute_m3_s + relative * scale_i`. The scale is the sum
of absolute P2 basis contributions from each incident tetrahedron before
assembly. Both limits must be finite and nonnegative, with at least one
positive. The default is `None`, preserving previous behavior.

The residual and scale use exact barycentric moments. When natural traction
faces are present, all pressure rows are checked. With no natural traction,
the pressure gauge replaces one mixed-system row, so that gauge row is not
checked. Invalid values, overflow or a failed row reject the trial without
committing its state. The option does not automatically tighten or retry the
linear solver; the caller must choose solver accuracy and acceptance limits
appropriate to the problem. It does not establish physical or clinical
accuracy.

The setting follows fluid options across matching-interface FSI endpoint
models. Binding a result to an endpoint model with different continuity limits
is rejected. Fluid checkpoints with limits use `HEMOP2L3`, which binds the
limits and optional backflow configuration. Existing disabled-limit layouts
retain `HEMOP2L1` or `HEMOP2L2`; these formats and checkpoint state bytes are
unchanged. The reader still requires a trusted matching model and does not
authenticate raw checkpoint data.

Focused tests cover analytic affine divergence, non-divergent flow, comparison
with quadrature, gauge-row handling, malformed limits, cancellation, rejection
without state mutation, checkpoint configuration mismatch, and restart with
and without backflow. On the archived first converted-pipe velocity field,
the Rust and independently written Python implementations agree across all
8,509 rows within `1.84e-16` in residual and `1.78e-15` in scale
([comparison receipt](evidence/p2-weak-continuity-pipe-comparison.json)).
That comparison checks the implementations, not the failed continuity gate.
It can be repeated from the archived trace and converted mesh:

```sh
cargo build --locked -p hemo-solver-3d --features tetra-stokes --example tetra_p2_continuity_probe
OPENBLAS_NUM_THREADS=1 python3 scripts/compare_p2_weak_continuity.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-pipe-fsi-sequence/step-001.json \
  target/debug/examples/tetra_p2_continuity_probe /tmp/heart-continuity-comparison
```

The earlier converted-pipe sequences were started before this option existed,
so it is not enabled in those frozen runs. A separate
[continuity-gated FSI sequence](pipe-fsi-continuity-plan.md#observed-first-step)
accepted its first step, which passed the independent continuity, coupled,
flux and momentum checks. The remaining steps, refinement and upstream
agreement remain open.
