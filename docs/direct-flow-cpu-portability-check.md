# Pre-run CPU portability and current-source replay

The original benchmark executable required the `gpu` Cargo feature even when
only its CPU backend was requested. This conflicts with the platform's optional
GPU direction. The adapter is being changed so CPU-only builds do not compile the
GPU backend; requesting `vulkan` from such a build must fail explicitly and must
not produce a successful result.

Before executing the check, freeze this plan and all three scientific plans.
Build both CPU-only and GPU-enabled executables from the current source. Verify
that CPU-only channel and Beltrami runs use the same initial conditions and
produce the same numerical outputs as the frozen prior CPU runs. Requesting
Vulkan from the CPU-only executable must exit nonzero with an explanatory failure
record. Then run the original channel/shear and the failed Beltrami campaigns with
the GPU-enabled current-source binary, unchanged cases and unchanged thresholds.
Compare every initial and final f32 distribution, physical velocity and density
array to the frozen campaigns. Report all exact matches or differences. Passing
the channel/shear plan and failing the Beltrami pressure-refinement gate must
remain distinguishable in JSON and process exit status.

These are local compatibility and regression checks after a build-feature change,
not independent clinical validation or a new opportunity to tune thresholds. The
original and replay timings remain descriptive observations, not a speedup claim.
All data are synthetic and local; no upload or publication is performed.
