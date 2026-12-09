# Internal-barrier planar channel benchmark

The [predeclared benchmark](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-barrier-channel-plan.md) **failed overall**:
the N=16 half-time-step run exceeded the fixed `1e-4` relative mass-drift limit
on both CPU and hardware Vulkan. Both trials computed their fields but were
rejected at commit, as required by that limit. The failure is preserved; it is
not a passed validation of the internal barrier.

The case uses two identical planar channels separated by explicitly supplied
stationary midpoint link barriers, including one across the periodic y edge.
Uniform x-directed body acceleration drives the flow; there is no prescribed
inlet or outlet pressure. The comparison uses an independent transient
Fourier solution at 12 s for fluid initially at rest, with no-slip planar walls.
All links crossing either wall were blocked in the saved masks, and both
observed plane transfers were exactly zero.

| Resolution and time step | CPU velocity L2 error | CPU flow error | CPU relative mass drift | Commit |
| --- | ---: | ---: | ---: | --- |
| N=4, h² | 2.3923% | 5.7501% | 0.00036% | Passed |
| N=8, h² | 0.5990% | 1.4375% | 0.00143% | Passed |
| N=16, h² | 0.1489% | 0.3584% | 0.00572% | Passed |
| N=16, h²/2 | 0.2539% | 0.0828% | **0.01409%** | **Rejected** |

Vulkan produced the same gate outcomes, with a `0.01409%` half-step mass drift.
The fixed spatial velocity-refinement and fine-grid velocity/flow checks passed
on both backends. CPU/Vulkan differences were below 0.0015% of the analytical
velocity norm and `3.57e-10` in any centered population. The fine-grid timestep
velocity difference was about 0.403% of the reference norm on both backends,
below the fixed 2% limit. Transverse velocity, two-layer symmetry and zero
wall-transfer checks also passed. These passing individual checks do not erase
the mass and commit failures.

The analytical reference assumes exactly zero initial velocity. Reconstructing
the actual f32 initial populations reveals small nonzero velocity, up to
`4.54e-7 m/s` in the half-step case, due to rounding and the force shift; the
reference was not fitted or adjusted to that state. Initial relative density
error was below `2.7e-8`. The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-channel-audit.json)
reconstructs every saved population and field, verifies barrier bits and wall
transfers, recomputes the analytical errors and all fixed gates, and records
this initial mismatch. Separate tests check the Fourier solution against the
heat equation and integral and verify that corrupted barrier and field files
are detected. The first preflight auditor incorrectly expected all shifted
populations to be zero; its failed check and corrected physical reconstruction
are both retained. The later audit permits examination of rejected trial output
and explicitly checks that the reported commit outcome matches the fixed gate.

The [run record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-barrier-channel-results.json) contains hashes,
per-process timing and resource use. Actual Vulkan hardware was an AMD Radeon
RX 6600 XT with RADV Mesa 26.2.3. CPU process peak RSS was about 11 MiB and
Vulkan process peak RSS about 38–43 MiB; each run was capped at 6 GiB address
space and 180 s. Fine half-step Vulkan allocated 121,912 bytes of explicit GPU
buffers and recorded about 0.077 s of device time for 6,144 steps. These tiny
channel measurements do not establish a general speedup. Exact executables,
source snapshots, arrays, logs and audit sources remain local under
`data/direct-flow-validation/voxel-barrier-channel-*`. Source hashes cover
selected files rather than the complete dependency closure.

The example passes Rust 1.88 and 1.95 checks with strict Clippy; the focused
barrier tests, audit tests and Rust 1.88 workspace check pass. The mass-drift
cause has not been established by this experiment; the solver's known
floating-point collision drift is a candidate, not a demonstrated explanation.
No anatomical geometry, pressure boundary, general 3D accuracy, FSI or clinical
validation is established. The earlier direct-solver pressure failure remains.
