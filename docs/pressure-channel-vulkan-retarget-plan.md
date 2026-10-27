# Compact Vulkan boundary retargeting for coupled channels

Freeze before implementation and measurement. The CPU coupling now validates a
full channel probe and reuses its interior for the corrected boundary. Vulkan
still performs two complete GPU trials and reads the entire field twice per
exchange. Keep the validated full GPU probe and its acceptance; after the
circuit advance, reconstruct the corrected pressure planes on the same Vulkan
device using only the two adjacent interior planes. Do not silently fall back
to CPU or software execution. The returned trial must preserve the original
interior, channel transfer, collision source and mass ledger. Capture the
maximum of the original-state and GPU post-collision interior speed before the
probe's old-pressure boundary is applied; combine that floor with the corrected
GPU boundary speed for the same Mach acceptance semantics.

Permit compact retargeting only for one-step Vulkan trials created by the same
GPU device instance, carrying private device and interior-peak provenance;
reject CPU, multi-step and different-device trials. Validate pressure targets,
positive finite populations, GPU status and device-loss/error scopes, resource
bounds and pure cancellation; do not expose a committable partial state on
failure. Preserve the probe's acceptance before advancing the coupled network,
the existing transfer and source checks, and conservative work budgets. Keep
the existing CPU retarget path unchanged. Record full channel trials and compact
boundary retargets as distinct timing counters; include all GPU setup, submission,
readback, device timestamps when supported and peak allocated buffers.

On the actual hardware, compare a corrected compact trial with an independent
second full Vulkan trial for nonuniform noncubic states, both collision modes,
unequal targets, and strict diagnostic/field bit identity. Exercise CPU/multi-
step/different-device rejection, invalid pressure, cancellation, busy/lost or
simulated backend failure, tight Mach and source budgets, checkpoint restart
and rollback. The full first probe must still be validated before any network
advance or corrected boundary operation. Tests must not use software fallback.

Using the archived pre-change executable from the CPU-retarget study and a new
source-bound executable, run the matched-length 512-cell synthetic GPU case:
three alternating old/new coarse pairs and one old/new fine pair. Require every
old and new run to reproduce the archived Vulkan step records, substep traces,
initial/final fields and final vessel cells bit-for-bit. Require the old path to
report two complete GPU trials per lattice step and the new path one full trial
and one compact boundary operation. Preserve and compare CPU output on the
previous matched CPU cases; do not change the reference or previously failed
vessel and Beltrami gates. Independently audit each trajectory, source/pressure/
mass ledgers, field masses, reference metrics, operation counts and timing
and validate exact f64 bits including signed zero. Record setup, transfer,
readback, compute and VRAM evidence with no minimum speedup as a correctness
gate. Single fine pairs do not establish a performance distribution.

Bound each process to 360 s, 2 GiB RSS, 128 MiB GPU buffers and >=1 GiB
sampled free VRAM, actively stopping on violations; campaign <=1800 s and
<=1 GiB output. Save sources, binaries, inputs, full trajectories, fields,
logs, failed runs and resource measurements. Run scoped CPU/network/coupling
tests, hardware GPU regressions, strict Clippy and formatting on Rust 1.88 and
1.99. This execution change does not establish general anatomy, clinical
accuracy, FSI, or resolution of the frozen scientific failures.
