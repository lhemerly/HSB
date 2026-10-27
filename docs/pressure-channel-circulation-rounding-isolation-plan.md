# Isolating rounded inputs in the f64 three-domain feedback case

Freeze before implementation or measurement. The archived 24³ channel,
512-cell 1D and 0D circuit f64 feedback study retained f32-rounded lattice
weights, relaxation and pressure-target conversions. Its pressure and
channel-flow errors still increased as the exchange interval shrank. Test
whether these specific shared conversions materially account for that trend;
do not change the archived study, its gates or any earlier failure.

For 492, 984 and 1968 steps, use the same saved initial f32 populations,
physical setup, existing 0D/1D integrator, maximum substep, two-port source
coupling and f64 channel algorithm. Run four modes: (1) baseline retaining
all three prior conversions; (2) full f64 boundary pressure division only;
(3) full f64 relaxation coefficient only; and (4) f32-derived weights
normalized to sum to one in f64, with the centered initial populations
translated so that every represented physical population is unchanged. The
normalization changes the equilibrium and pressure boundary as well as the
weight offset; it is a matched model perturbation, not solely a change in a
mass ledger. Keep the other two rounded inputs fixed in each mode. No mode
combines changes. The baseline must reproduce the prior f64 records and final
populations bit-for-bit except for timing metadata.

For every step require positive finite populations and circuit volumes, Mach
<=0.15, pressure roundtrip <=1e-5 Pa, channel mass residual <=1e-8 of initial
channel mass, global mass residual <=1e-9 of initial total mass, and absolute
per-step aggregate collision source <=1e-8 of initial channel mass. Require
matching 1D substep traces between modes and baseline, valid positive 1D final
cells, and <=0.05 error versus the previously audited linear reference for
phase pressure, channel and vessel flow. Require mode-versus-baseline maximum
four-phase differences <=0.005 for pressure, both channel flows and both
vessel flows, and final field pressure max, velocity relative L2, 1D area and
flow differences <=0.005 using the previously declared scales. For weight
normalization require initial physical populations agree with baseline to
1e-15 absolute. Save the physical initial equivalence error rather than
assuming it. Report full signed phase errors and pairwise timestep trends for
each mode, including channel midpoint times; these are observations under an
approximate reference, not temporal-order claims. Report each perturbation's
maximum phase difference versus baseline and its change in signed final
pressure-difference and channel-flow reference errors. No effect-size
threshold may be invented after seeing results.

Preserve all first/final channel fields, 1D final states, step histories, raw
seeds, source snapshots, input and binary hashes, logs, positive and failed
gates, resource measurements and f32/f64 baselines. Independently reconstruct
the first channel step for every mode from the original physical seed, verify
all mass and source ledgers, port and pressure laws, initial field equivalence,
final field mass, substep schedules, numerical comparisons and frozen failures.
Separate audit integrity from numerical outcomes. Run scoped tests and strict
Clippy on Rust 1.88 and 1.99. Per process <=120 s, <=2 GiB RSS; campaign
<=1800 s and <=1 GiB output. This is one rigid synthetic geometry; no patient,
clinical, general 3D or FSI conclusion follows.
