# Opt-in collision mass correction

The aligned pressure-channel component now offers
`CollisionMode::RestMassCorrection`. It retains the original collision and then
uses a compensated sum of the f32 population changes to correct the rest
population. This avoids changing momentum directly and records the remaining
collision mass change in the existing ledger. The default is still `Legacy`.
A caller selects the experimental mode with
`state.with_collision_mode(CollisionMode::RestMassCorrection)`; trials, clones,
split steps and commits retain it. `from_shifted` restores legacy mode, so a
caller restoring a corrected run must explicitly reselect the mode. Changing
modes does not alter the saved populations.

The [predeclared experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-conservative-collision-plan.md)
replayed identical saved synthetic pressure histories for 363, 726 and 1452
steps with both modes on CPU and hardware Vulkan. Across these cases, absolute
cumulative collision mass was at most `3.82e-6` of the matched legacy result
on either backend, exceeding the required 10-fold reduction by a wide margin.
For example, at 1452 steps it changed from `2.447e-9 kg` to `−1.853e-16 kg`
on CPU and from `2.447e-9 kg` to `3.314e-16 kg` on Vulkan. These are **net
cumulative** changes; they do not imply each individual collision is exact.

All cases met the fixed positivity, Mach, collision-adjusted ledger and
field-comparison limits. The largest final corrected-versus-legacy CPU pressure
difference was `3.06e-4` of the initial pressure difference; the largest
corrected CPU-versus-Vulkan pressure difference was `3.48e-5`. The respective
largest relative velocity L2 differences were `4.92e-5` and `8.37e-6`.
Maximum normalized outlet-flow differences were `1.35e-5` and `7.99e-6`.
These are paired comparisons on the specified prescribed-pressure histories,
not independent anatomical accuracy validation.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-rest-collision-audit.json)
reconstructed endpoint masses and collision-adjusted ledgers from saved
fields and histories, and compared one streamed/collided step with a separate
f64 calculation. Its maximum one-step interior population difference was
`5.81e-10`; maximum reconstructed mass-ledger disagreement was `7.05e-19 kg`.
Both backends passed the corrected noncubic asymmetric-pressure, split-step,
cancellation and rejection tests. CPU tests pass on Rust 1.88 and 1.99;
Clippy with warnings denied passes on both for all solver targets with GPU
support. The current workspace check passes.

The GPU was an AMD Radeon RX 6600 XT using RADV/Mesa 26.2.3. The 12 final
campaign runs used at most 3.93 MB of allocated GPU buffers and about 47.5 MiB
peak process RSS; their elapsed times and device timings are in the
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-rest-collision.json). The final
campaign took 4.61 s including its cached build. Earlier
[records](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-rest-collision-v1.json) and
[rerun evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-rest-collision-v2.json) are preserved.
After fixing a GPU test-module layout issue and adding an explicit corrected-mode
rejection test, the campaign was rerun against the final source and binary.
All 12 final field files match both earlier campaigns exactly; the final binary
matches a fresh release build. Full inputs, fields, histories, logs, source
snapshots and independent one-step runs are in
`data/direct-flow-validation/pressure-channel-rest-collision-v3`.

The corrected mode remains opt-in and research-only. `ChannelAcceptance`
still checks the collision-adjusted ledger; it does not by itself set a bound
on cumulative collision mass. The prescribed histories are not a live
reservoir-coupling test, and the earlier coupled pressure-sensitivity failure,
Beltrami pressure-refinement failure, general-boundary coverage and clinical
validation remain unresolved. The new work is local.
