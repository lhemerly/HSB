# Synthetic image mask through electrical activation to solid dynamics

After the [predeclared image-to-volume and electrical check](mask-to-volume-plan.md), use that exact image-derived synthetic block mesh and its electrical result as inputs to the existing active dynamic solid. Clamp the minimum-x block face, apply no external load, and use the illustrative material and first-activation pulse in `br77-mask-dynamics.json`. Run 100 steps of 0.001 s, saving all 101 frames. The electrical source ends at 0.02 s; motion after that relies on the explicit no-reactivation assumption. The block mesh is a coarse synthetic ellipsoid approximation, not labeled myocardium or a patient heart.

Require exact mesh and electrical-run hashes in the mechanics receipt. Independently reconstruct each saved frame's tension, lumped mass, finite-strain forces, kinetic/passive energy and active work using the existing NumPy audit. Require its declared force and energy checks, fixed-node conditions, field hashes, and finite values; report failures. These checks do not establish realistic material, myocardial fibers, anatomical correctness, pressure loading, external solver agreement, or clinical validity.

## Initial energy audit: failed

The 100-step solver run completed. The existing slab audit rejected its first step: the independently reconstructed passive strain energy was `1.1803124457e-16 J` versus `1.1807906958e-16 J` recorded, an absolute difference of `4.783e-20 J`, above the predeclared `2e-20 J + 1e-7 relative` bound. A diagnostic that continued past that check found the same bound also failed at step two (`6.035e-20 J` absolute difference); the largest absolute strain-energy difference across all saved frames was `2.129e-19 J`. Its independently reconstructed maximum free-force norm was `1.128e-13 N`. The diagnostic does not change the failed gate. The image-derived volume is about three orders of magnitude larger than the slab used to choose the old absolute allowance; finite-precision cancellation is a candidate explanation, not yet an established cause.

## After the precision fix

The targeted small-strain energy evaluation was corrected as described in [the precision follow-up](mask-energy-precision-plan.md). The same 100-step image-derived run completed again, and the independent extended-precision audit passed the originally stated per-frame strain-energy, force and work limits. The saved probe trace was byte-identical to the earlier run. The original audit failure remains recorded above; neither result establishes physiological or clinical accuracy.

To reproduce, use the [end-to-end example](mask-to-volume-cli.md), then run `python3 scripts/audit_electrical_dynamics_energy.py /private/path/demo-volume/mesh.vtu /private/path/demo-electrical /private/path/demo-dynamics`. The audit requires NumPy with at least a 63-bit `longdouble` mantissa; the Rust runner does not.
