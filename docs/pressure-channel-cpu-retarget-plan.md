# Reuse the validated channel interior for CPU coupling

Freeze before implementation or measurement. The current staggered CPU
transaction computes and validates a one-step channel probe, advances the
reservoir/circuit using its link transfers, then repeats the complete channel
step from the same committed state with a corrected boundary pressure. Pull
streaming, collision, link transfers and interior mass for that step depend
only on the old state; the new pressure target is used only to reconstruct
boundary nodes. Preserve the full probe trial and its acceptance. After it is
accepted, reconstruct only the boundary nodes of that retained one-step CPU
trial at the corrected pressure and recompute the maximum Mach diagnostic using
the original-state/interior peak and new boundary peak. Keep every source,
pressure, mass and acceptance check and the existing CPU work-budget limit.
The ordinary CPU coupling and joint 3D/0D/1D path both use this operation;
Vulkan remains on its existing two complete GPU trials, with no CPU fallback.

A reusable retarget operation must only accept a one-step CPU trial with its
private non-boundary peak provenance; reject multi-step and unsupported trials.
It must validate the replacement target, check cancellation, preserve the
initial/final interior mass, collision and link transfer records, recompute
boundary populations and maximum Mach, and return a trial subject to the same
commit acceptance. A failed retarget must not mutate the committed state.
Test both collision modes, nonuniform states and unequal targets, compare the
retargeted state and every diagnostic bit-for-bit with a second complete CPU
trial, and cover invalid target, cancellation, unacceptable Mach, multi-step
rejection, split/restart and joint rollback. Existing GPU failure and hardware
regressions must remain unchanged. The prior full-step probe validation must
still reject a bad probe even if the corrected trial would otherwise pass.

Compare the pre-change saved exact executable and this change's exact executable
on the archived matched-length 512-cell coarse and fine CPU experiments, using
the same seed and CPU configuration. Alternate old/new on the coarse case for
three pairs; run old/new once each on the fine case. Every optimized run must
reproduce the matching old backend's complete step records and initial/final
fields bit-for-bit, including collision/source and all 1D substeps. Require the
old executable to reproduce its frozen histories and field hashes as well.
Independently verify source/binary/data hashes, all step mass/source and pressure
ledgers, initial/final field mass, exact records, and the frozen reference
metrics and prior failure gates. Report wall, setup/solve where available and
RSS separately; no minimum speedup is a correctness gate, no GPU speedup is
implied, and single fine pairs do not establish a timing distribution.

Use active per-process limits of 360 s and 2 GiB RSS, campaign <=1800 s and
<=1 GiB output. Run scoped CPU/network/coupling tests, explicit hardware Vulkan
regressions, strict Clippy and formatting on Rust 1.88 and 1.99. Preserve both
old and new executables, inputs, logs, records and failures. This is a numerical
execution optimization for the existing synthetic aligned-channel contract;
it does not establish arbitrary anatomy, clinical accuracy, FSI, or resolution
of the earlier Beltrami and vessel refinement failures.
