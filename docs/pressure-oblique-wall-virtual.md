# Wall-aware virtual samples at pressure corners

The [fixed experiment](pressure-oblique-wall-virtual-plan.md) replaced the missing inward pressure-link sample with a wall-aware virtual value. Its velocity is a linkwise linear extrapolation through zero at the known stationary wall; its density and post-collision nonequilibrium component are copied from the adjacent fluid cell. This is a research adaptation of ideas in [ghost-fluid](https://doi.org/10.1002/fld.2573) and [nonequilibrium-extrapolation](https://cpb.iphy.ac.cn/en/article/doi/10.1088/1009-1963/11/4/310) work, not a validated reproduction of either method.

**The fixed stage failed.** The N=8 case completed but its transverse fraction exceeded the 1% limit. N=16 at 1x completed and passed its individual checks; the 2x and 4x cases stopped at their first nonpositive physical population. Their final-time errors and the N=16 timestep comparison are unavailable, so the latter fails for missing results.

| Case | Outcome | Time reached | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | Completed; transverse gate failed | 0.20000 s | 3.73% | 6.95% | 3.88% | 1.034% |
| N=16, 1x | Completed; individual gates passed | 0.20000 s | 1.85% | 7.16% | 2.10% | 0.476% |
| N=16, 2x | Nonpositive population at step 324 of 726 | 0.08926 s | — | — | — | — |
| N=16, 4x | Nonpositive population at step 228 of 1452 | 0.03140 s | — | — | — | — |

At the two N=16 stops, a separate [scalar location check](evidence/pressure-oblique-wall-virtual-stop-analysis.json) found two nonpositive populations per stored periodic plane at the same inlet-side fluid cell. That cell has both virtual pressure links and interpolated wall links. The immediately preceding saved states had positive populations, and the terminal maximum Mach numbers were 0.0160 and 0.00284, respectively. These observations locate the first detected failures but do not establish a unique instability mechanism.

The smallest fluid-to-wall fraction for a virtual link was 0.226 at N=8 and 0.291 at N=16. The corresponding largest unclipped velocity-extrapolation factors were 3.42 and 2.43. The interpolation is zero at the wall along the specified link, but copied nonequilibrium populations and an oblique extrapolation do not establish physical wall stress or exact cap pressure. Three N=8 and nine N=16 links per plane use the virtual construction. No finer or aligned challenge was run because the fixed stage failed.

The [independent audit](evidence/pressure-oblique-wall-virtual-audit.json) reconstructed wall intersections, the virtual values, full-3D first and terminal updates, pre-collision states, corrections and first/last ledgers. The largest population discrepancy was `2.78e-17`, and the largest ledger discrepancy `2.68e-22 kg`. The maximum terminal mass imbalance without numerical-source subtraction was `3.03e-16` of initial mass, including stopped states; this does not make an invalid run acceptable. The audit reuses the earlier topology and does not independently replay every intermediate timestep. The stop-location analysis was repeated byte for byte.

The four forward processes took 1.82 s total and at most 106,452 KiB child RSS; the measured audit took 2.42 s and 113,892 KiB child RSS. The [run](evidence/pressure-oblique-wall-virtual-run.json), [audit resource record](evidence/pressure-oblique-wall-virtual-audit-resource.json), [archive record](evidence/pressure-oblique-wall-virtual-archive.json) and [verified supplement](../data/direct-flow-validation/pressure-oblique-wall-virtual.tar.gz) preserve states, ledgers, selected source and failed outcomes. The archive also verifies the prior control manifest, outputs and terminal states; earlier archives retain input fixtures. Selected snapshots do not capture the full dependency closure.

No production solver was changed. This reused synthetic study does not establish general, GPU, anatomical, patient-specific or clinical validity.
