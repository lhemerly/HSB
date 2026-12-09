# Compressible channel and reservoir diagnostic

The synthetic lattice/channel coupling still fails its fixed pressure
sensitivity trend. A [separately planned diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-compressibility-plan.md)
compares it with a linear compressible channel containing viscous transverse
modes and two compliant reservoirs. The reduced model is inspired by viscous,
compressible [fluid transmission-line models](https://msc.fe.uni-lj.si/Papers/MCS_Blazic2004.pdf),
but is an approximation for this rectangular channel; it does not include
all three-dimensional or nonlinear effects.

The [first study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-compressibility-first.json)
completed all runs and passed its storage and passive-energy checks, but failed
its fixed convergence criterion for the 363-step case: the 32-to-64 axial
pressure and flow differences were `2.70e-6` and `1.13e-5`, above the
respective `1e-6` and `1e-5` limits. That failed result is preserved.

A separately specified [finer follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-compressibility-refinement-plan.md)
compared 128 versus 256 axial intervals, 64 versus 128 transverse modes, and
128,000 versus 256,000 maximum RK4 steps. All three sound-speed cases passed
the same convergence, storage and passive-energy limits. Across all cases,
the largest normalized phase discrepancies were `6.92e-7` in pressure and
`2.89e-6` in flow. The 12 CPU runs took 304.61 s in total, with maximum
process RSS about 24.7 MiB.

The following signed final pressure-difference changes are normalized by the
initial pressure difference. The intervals represent the 363-to-726 and
726-to-1452 lattice-step settings; their sound speeds and lattice relaxation
both change. The model takes the sound speed from each setting:

| Change in setting | Reduced compressible model | f64 lattice |
| --- | ---: | ---: |
| 363 → 726 | −4.355e-5 | +5.029e-5 |
| 726 → 1452 | −1.089e-5 | +5.137e-5 |

The signs remain negative under each separate refinement of the reduced model.
For this case, the compressibility effect represented by that model therefore
opposes the lattice trend rather than explaining it on its own. This is not a
proof of the lattice failure's cause: the reduced model omits three-dimensional
and nonlinear effects, and the lattice relaxation and discretization also vary.
The original coupling and Beltrami acceptance failures remain unchanged.

The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-compressibility-audit.json) independently
rebuilds the smaller reduced system as a matrix and compares its eigen-solution
with all saved RK4 phase observations. Maximum normalized pressure and flow
discrepancies were `2.75e-13` and `4.90e-13`. It also checks the source and
binary hashes, saved convergence comparisons, conservation and energy records,
and signed changes across the separate refinements. This verifies the model's
implementation and reported convergence, not its adequacy as a physical
reference for general 3D flow.

The [follow-up record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-compressibility-refinement.json)
contains the complete measurements and input/source/binary hashes; raw reports
and logs are in `data/direct-flow-validation/pressure-reservoir-compressibility-v1`
and `data/direct-flow-validation/pressure-reservoir-compressibility-refinement-v1`.
The diagnostic compiles on Rust 1.88 and passes Rust 1.99 Clippy with warnings
denied. It is CPU-only local research and is not a clinical or anatomical model.
