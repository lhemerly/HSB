# Rounded lattice weights and collision mass

The saved f64 pressure-channel trajectories report a small positive cumulative
collision mass change. This is a numerical source, not a physical prescribed
source. The conservation ledger explicitly subtracts collision changes, so a
small **collision-adjusted** residual alone does not establish source-free
mass conservation.

The rounded f32 D3Q19 weights sum to `1 + 1.4901161193847656e-8`. At zero
velocity, the centered equilibrium used in these experiments produces a
collision density change proportional to `omega*(sum(weights)-1)*rho`.
That identifies a mechanism for the source; nonzero velocity and f32 rounding
also affect the full calculation.

A separately planned [diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-weight-normalization-plan.md)
normalizes the rounded weights in the existing f64 diagnostic and translates
the centered seed so every physical population remains unchanged. It keeps the
same f32-rounded relaxation and pressure target conversions. This changes the
equilibrium and boundary reconstruction as well as the collision mass term;
it is not a production solver change.

| N=16 steps | Original cumulative collision | Normalized-weight cumulative collision |
| ---: | ---: | ---: |
| 363 | +5.352e-10 kg | −1.226e-13 kg |
| 726 | +1.168e-9 kg | −6.669e-14 kg |
| 1452 | +2.447e-9 kg | −3.486e-14 kg |

The diagnostic reduces the absolute cumulative source by factors of about
4,400 to 70,000 over these three cases. It does not eliminate all source terms:
the weights still originate from rounded f32 values, and finite-precision and
velocity-dependent terms remain. The matched initial physical populations
agree exactly in the independent check; all three cases pass the predeclared
positive-state, Mach, collision and collision-adjusted mass checks.

The normalized-weight final pressure differences still **fail** the frozen
sensitivity trend: the signed normalized 363→726 and 726→1452 changes are
`+4.9357e-5` and `+4.9483e-5`. The finer change remains slightly larger.
The original-weight values were `+5.0290e-5` and `+5.1367e-5`. Thus this
weight normalization substantially reduces the numerical mass source but does
not, by itself, resolve the observed pressure trend. It does not change either
previously failed acceptance result.

An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-normalized-weight-audit.json)
reconstructs the two first steps from the original seeds, verifies initial
physical-population equivalence, source/binary/report hashes, all saved mass
ledgers and final field masses, and reproduces the failed sensitivity trend.
The maximum first-step transfer or collision disagreement is `2.52e-20 kg`.
The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-normalized-weight.json)
contains all outcomes and comparisons. Raw final fields, histories, logs and
source snapshots are in
`data/direct-flow-validation/pressure-reservoir-normalized-weight-v1`; the
three runs took about 3.59 s, with peak process RSS about 24.5 MiB.

The diagnostic compiles on Rust 1.88 and passes Rust 1.99 Clippy with warnings
denied. It is a matched synthetic CPU experiment. A change to reusable CPU or
Vulkan solvers would need a separate conservation, accuracy, stability and
backend-parity validation before adoption; no general coupling, patient or
clinical acceptance is claimed. All new work is local.
