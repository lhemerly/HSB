# Pre-run measurement addendum

The [frozen benchmark plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-benchmark-plan.md) specifies GNU
`/usr/bin/time -v` for per-run peak host RSS. The selected host has no GNU
`time` executable. Before any benchmark campaign run, substitute Linux
`wait4` on the direct solver child and record its `ru_maxrss` in KiB. The solver
is one process with worker threads; its GPU driver and other system activity are
not included as separate process memory. The 2 GiB host-RSS gate is unchanged.

Linux [`wait4`](https://man7.org/linux/man-pages/man2/wait4.2.html) returns
resource usage for the waited child, and [`getrusage`](https://man7.org/linux/man-pages/man2/getrusage.2.html)
defines `ru_maxrss` as maximum resident set size in KiB on Linux. Device-wide
VRAM counters remain a separate, sampled measurement with the limitations in the
original plan. The analytical cases, configurations, numerical gates, resource
limits and no-upload policy are unchanged. The original plan and the addendum
are both hash-pinned before the campaign.
