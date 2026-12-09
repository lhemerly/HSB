# Directional connection transfers in a closed 0D circuit

`ClosedLoop::simulate_with_directional_transfers` integrates compartment
volumes and separate forward and reverse transfer magnitudes at the same
adaptive ODE stages. The returned values are cumulative m³, begin at zero at
the first requested time, and follow the original connection order. Forward
is from `from` to `to`; reverse is its opposite. Subtracting reverse from
forward gives the signed net transfer, while retaining both quantities reveals
flow that would otherwise cancel. The existing net-transfer operation remains
available.

For an interval, subtract each cumulative value at its start from that at its
end; divide by elapsed seconds for the interval's mean directional flow.
Adaptive integration tolerances apply to all these states. Sampled volume
positivity is checked, but positivity between output times is not guaranteed.
Values are not clamped, and long cumulative sums or subtraction of nearby
totals need separate precision checks. These quantities do not measure valve
mechanics, pressure work, physiological validity or clinical benefit. The
separate [comparison mode](circuit-directional-comparison.md) can expose these
quantities through local replay, HTTP and MCP.

The [fixed verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circuit-directional-transfers-plan.md) checks
analytical forward and reverse equilibration, the time origin and two parallel
links. A separate reversing-flow fixture is independently integrated in Python
with two fixed RK4 step sizes. At every sampled time the adaptive directional
transfers agreed with the finer reference within 6.44e-15 m³; the reference
final values differed by at most 9.26e-15 m³. The maximum node-volume balance
residual was 4.09e-19 m³. Across two synthetic seconds the model transferred
9.668 ml forward and 0.508 ml reverse, for 9.160 ml net. These are illustrative
numbers for the chosen circuit, not patient measurements.

The [verification record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-transfers.json) retains
checks, hashes, timings and resource usage; the exact fixture output, reference
arrays and source snapshots remain in the local validation directory. Tests,
Clippy and formatting passed on Rust 1.88 and 1.99 as applicable, along with a
workspace check; see the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/circuit-directional-transfers-build.json).
The first Clippy run identified two iterator-style warnings; they were fixed
before the recorded checks and the numerical validation was repeated.
