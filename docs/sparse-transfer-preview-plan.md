# Compact pressure transfer preview and coupled single-pass transaction

The compact pressure solver streams all interior links from committed old
populations before writing new pressure ghosts. Thus the next step's per-port
outward transfers depend only on the committed state and topology, not on the
new pressure target. Implement a bounded read-only preview that performs the
same ordered per-link mass calculation and returns port identity, mass, nominal
flow and end time; it does not compute collision, validate a future pressure
target or guarantee acceptance of the subsequent step. Reject staged state,
invalid clock and cancellation, and do not mutate the state.

Add an opt-in compact 3D/0D/1D transaction that uses this preview to advance
the circulation, then runs the final-pressure 3D step once. Retain the original
two-solve method as the default. Both paths must check the actual final port
transfers against the preview, pressure and mass tolerances, collision budget,
and final solver acceptance before a joint commit. The opt-in path deliberately
does not test a discarded trial using the old pressure; consequently rejected
old-pressure trials may have different outcomes and it must not be described
as equivalent for every invalid candidate. Neither path is a converged implicit
coupling: new ghost pressures affect subsequent streaming, not this step's
already-read populations.

Before promotion, compare exact f64 port transfer bytes under different valid
target pressures, nonuniform populations and fractional nodes, and compare
every step, final population, network state, 0D volumes and collision ledger
between paths on the synthetic aligned multiscale fixture, including split
transactions. Check cancellation, staged state, bad time and work-limit
rejection and preserve the input on every failure. Independently reconstruct
one set of port transfer sums from compact source indices and populations.
Benchmark both paths separately on the same synthetic N=12 aligned-channel
initial state for 123 steps with three repeated bounded CPU processes per path;
require all final checkpoints and per-step recorded quantities to match exactly,
and record times without a fixed speedup gate.
Use at most 120 s, 2 GiB RSS and 256 MiB retained output per process, and at
least 2 GiB free disk space. No claim of general boundary, anatomical, GPU or
clinical accuracy follows from these tests.
