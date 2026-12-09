# Compact Vulkan boundary retargeting

The Vulkan coupling path now retains and validates its full one-step channel
probe, advances the circuit, and reconstructs the corrected pressure boundaries
on the same GPU from the two adjacent interior planes. It reads back those
boundary planes instead of repeating the full channel step. The trial carries
private GPU-instance and interior-speed provenance, so only a single-step probe
from that GPU can use this operation. GPU errors do not fall back to CPU or
software. The existing collision, transfer, mass, pressure and acceptance checks
remain, and failed or cancelled work leaves the committed state unchanged.

The `CouplingGpuTiming.channel_trials` counter now counts full streaming and
collision trials; `boundary_retargets` separately counts compact boundary-only
operations. Their setup, submission, readback and available device timestamps
are included in the aggregate timing. The original conservative work limit is
unchanged. CPU uses its independently implemented retarget path.

The [predeclared comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-vulkan-retarget-plan.md) ran the
archived old executable and the new executable on the matched-length 512-cell
vessel cases. Every old and new Vulkan run reproduced the frozen step records,
final vessel cells and initial/final fields. Two new CPU regression runs also
reproduced the archived CPU results. The independent [bit-level audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vulkan-retarget-bit-audit.json)
checked every saved f64 trajectory value, including signed zero; a separate
[scientific audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vulkan-retarget-audit.json)
reconstructed mass/source ledgers, pressure laws, ports, field masses and
reference metrics.

| Vulkan case | Old process wall | New process wall | Samples |
| --- | ---: | ---: | --- |
| 24×24×24 / 492 | 5.60 s | 3.54 s | median of three alternating pairs |
| 47×48×48 / 1968 | 133.12 s | 72.40 s | one old/new pair |

The observed reductions were 36.8% and 45.6%, respectively. The fine result is
one pair, not a timing distribution or a general performance guarantee. On that
fine run, complete GPU trials fell from 3,936 to 1,968, with 1,968 compact
boundary operations. Summed device timestamps fell from 2.82 s to 1.46 s;
the reported readback interval fell from 58.86 s to 31.02 s. That interval
includes host-side processing and validation, so it is not a pure transfer
measurement. The GPU was an AMD Radeon RX 6600 XT with RADV Vulkan. Sampled
device-wide VRAM peaked at 791,384,064 bytes of 8,573,157,376; peak process
RSS was 120,896 KiB. The monitor enforced the declared limits.

Hardware tests compare compact correction with an independent full GPU trial
for nonuniform noncubic states and both collision modes, and exercise invalid
targets, CPU/multi-step/different-device provenance, cancellation, simulated
loss and busy-device errors, tight Mach acceptance, split restart and rollback.
A separate test cancels after GPU submission and confirms the device remains
usable. Scoped solver, network and coupling tests, hardware regressions, strict
Clippy and formatting passed on Rust 1.88 and 1.99; the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vulkan-retarget-build.json)
and [supplemental acceptance record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vulkan-retarget-acceptance.json)
contain commands and source hashes.

The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-vulkan-retarget.json) retains
all individual measurements and hashes. The earlier failed vessel and Beltrami
gates remain unchanged; this execution optimization does not establish general
anatomy, FSI or clinical accuracy. Full old/new binaries, trajectories, fields,
logs and source snapshots remain local in
`data/direct-flow-validation/pressure-channel-vulkan-retarget-v1`.
