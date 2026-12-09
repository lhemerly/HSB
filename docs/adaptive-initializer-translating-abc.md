# Adaptive initialization on translating ABC flow

The density-relaxed adaptive initializer **failed its pressure checks** on the
already archived translating, unequal-amplitude ABC field. It reduced velocity
error but increased lattice-pressure error with refinement. The matched
usual-equilibrium control passed the declared checks. This is a new comparison
for the initializer on a previously observed synthetic field, not an independent
patient or anatomical validation case.

The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/adaptive-initializer-translating-abc-plan.md) uses the
frozen initial populations, exact translated analytical velocity and mean-free
pressure, and legacy centered voxel collision on CPU and hardware Vulkan.
Velocity error is normalized by the norm of the fluctuating field after removing
the constant analytical drift. The table shows CPU results; Vulkan led to the
same gate outcomes.

| Grid | Equilibrium velocity error | Relaxed velocity error | Equilibrium pressure error | Relaxed pressure error |
| --- | ---: | ---: | ---: | ---: |
| 12³ | 3.038% | 0.834% | 7.817% | 3.954% |
| 24³ | 0.754% | 0.206% | 2.187% | 5.148% |
| 48³ | 0.189% | 0.052% | 0.500% | 6.184% |

The relaxed candidate failed the fixed fine-pressure limit of 5%, the pressure
refinement requirement, and the requirement that fine-grid pressure be no
worse than the control on both backends. It passed the declared velocity,
mass, Mach, timestep-sensitivity and CPU/Vulkan parity checks. The control
passed its declared checks. The prior translating-ABC study used a different
ordinary solver and a velocity-derived pressure diagnostic; its results are not
an identical solver replay and are not replaced here.

The relaxed initial lattice pressure itself differed from the analytical
initial pressure by about 9.17% at 48³, compared with 0.164% for the
matched equilibrium seed, while the initializer preserved the target lattice
velocity within its specified rounding bound. This is evidence of an
initialization discrepancy, not proof of its cause. In particular, the uniform
background drift is a possible contributor that this comparison does not
isolate. The 48³ adaptive run stopped at 1,088 of 4,608 allowed iterations;
the two final checkpoint ratios were `9.50e-6` and `8.51e-6`. A satisfied
stopping criterion does not by itself establish accurate pressure.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-initializer-translating-abc-audit.json)
reconstructs every seed and final field from populations, checks the exact
archived input hashes, recomputes both checkpoint ratios, the stop decisions and
all planned gates, and compares a vectorized independent initializer step for
each seed. Maximum one-step population difference was `9.81e-14`; maximum
CPU/Vulkan differences were `1.74e-5` of the fluctuating velocity norm and
`2.77e-4` of the analytical pressure norm. The previous analytical-field
identities and source hashes were checked before running. The
[run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-initializer-translating-abc-results.json) retains
all failed gates, source/seed/output hashes, process limits and timings.

On this machine, the 48³ adaptive initialization took 17.38 s and about
125.4 MiB peak RSS. The subsequent relaxed CPU solver process took 3.63 s;
the Radeon RX 6600 XT Vulkan process took 0.317 s, including setup and
readback, with 25,657,752 bytes of explicitly allocated GPU buffers. These are
separate single-run measurements: CPU initialization must be included in an
end-to-end comparison. Peak sampled device-wide VRAM across the study was
about 773 MiB and can include other workloads or miss peaks. The campaign took
about 30.3 s under the fixed resource limits. Raw inputs, seeds, fields,
executable snapshots and logs remain local in
`data/direct-flow-validation/adaptive-initializer-translating-abc-*`; selected
source hashes do not cover the complete dependency closure.

Focused tests and example Clippy checks pass on Rust 1.88 and 1.95; the Rust
1.88 workspace check passes. This failure limits the candidate's demonstrated
periodic validity and leaves it unadopted. It does not change the original
Beltrami or mixed-flow failures, or establish general boundaries, pressure
ports, moving walls, FSI, patient accuracy or clinical suitability.
