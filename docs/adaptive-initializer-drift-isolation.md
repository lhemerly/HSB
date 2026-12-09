# Matched zero-drift initializer control

The [fixed comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/adaptive-initializer-drift-isolation-plan.md) **did not
support the proposed large-drift-effect criterion**. At 48³, the relaxed seed's
initial lattice-pressure error was 7.490% without uniform drift and 9.166%
with the previously tested drift. The ratio was **0.817**, above the
predeclared 0.25 threshold. Changing the drift reduced the error in this pair,
but a substantial error remained; the norms cannot be interpreted as an
additive decomposition of causes.

The two initial equilibrium seeds use the same fluctuating unequal-amplitude ABC
field and analytical initial pressure. Their mean-free lattice pressures differed
by 0.111% of the analytical pressure norm at 48³, and their fluctuation
velocities differed by `3.30e-6` of the analytical velocity norm, both within
the fixed pair-matching limits. The observed difference therefore compares
closely matched f32 inputs, though it does not establish exact Galilean
invariance or isolate the microscopic numerical mechanism.

The zero-drift relaxed solver comparison **also failed overall**. Its 48³
pressure error met the individual 5% bound but was worse than the equilibrium
control; its pressure errors did not decrease at every refinement. CPU results
are shown below; hardware Vulkan gave the same gate outcomes.

| Grid | Equilibrium velocity error | Relaxed velocity error | Equilibrium pressure error | Relaxed pressure error |
| --- | ---: | ---: | ---: | ---: |
| 12³ | 3.044% | 0.838% | 7.829% | 3.828% |
| 24³ | 0.755% | 0.207% | 2.190% | 1.031% |
| 48³ | 0.189% | 0.052% | 0.497% | 4.428% |

Both variants passed the fixed velocity, fine-grid accuracy, mass, Mach and
CPU/Vulkan parity checks; the equilibrium control also passed pressure
refinement. The relaxed candidate failed pressure refinement and the
fine-pressure-not-worse requirement on both backends. The drifted case's
original failure remains unchanged. These are the same field family and
previously observed conditions, not a new held-out physiological case.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-initializer-drift-isolation-audit.json)
checks all saved population and input hashes, independently reconstructs the
matched starting moments, initializer step, checkpoint ratios, stop decisions,
fields, analytical errors and fixed gates. The largest one-step population
difference was `1.34e-13`. At 48³ the adaptive zero-drift seed stopped after
832 of 4,608 allowed iterations with two final ratios below `1e-5`; that
stopping result does not establish accurate pressure. Separate checks verify
the zero-drift analytical divergence, curl and momentum identities. The
[run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-initializer-drift-isolation-results.json) binds
previous inputs and outputs, new source and executable snapshots, resource
limits and all run hashes.

The 48³ adaptive initialization took 13.03 s and about 125.4 MiB peak RSS on
CPU. Its subsequent CPU solver process took 3.58 s; the Radeon RX 6600 XT
Vulkan process took 0.318 s, including setup and readback, with 25,657,752
bytes of explicit GPU buffers. These are separate single-run measurements;
initialization is part of end-to-end cost. Peak sampled device-wide VRAM was
about 779 MiB, may include other workloads and can miss short peaks. The full
campaign took 22.74 s within the declared limits. Raw data, executables and
logs remain local under `data/direct-flow-validation/adaptive-initializer-drift-isolation-*`;
selected source hashes do not cover the full dependency closure.

The new seed generator and solver examples pass strict Clippy on Rust 1.88
and 1.95, focused solver tests pass on both, and the Rust 1.88 workspace check
passes. The periodic initializer remains unadopted. This single matched pair
does not resolve the original Beltrami pressure failure, validate other
boundaries or geometry, or establish patient or clinical accuracy.
