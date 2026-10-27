# Link-wise pressure closure on the oblique channel

The [fixed experiment](pressure-oblique-link-closure-plan.md) tested a research-only link-wise pressure rule using each incoming link's geometric cap intersection. It adapts pressure interpolation and anti-bounce-back formulas described in [Ginzburg et al.](https://www.global-sci.com/cicp/article/view/5523) and [Sega's thesis](https://zaguan.unizar.es/record/1884/files/TUZ_0009_IES_01.pdf?version=1) to the existing weakly compressible equilibrium. The adaptation, its initial pre-collision state and the wall-adjacent fallback are explicit in the plan; theoretical accuracy for this combination is not established.

**The fixed overall stage failed.** All four runs completed and passed their individual velocity, pressure, cap-flow, positivity, Mach and recorded mass-accounting limits. The N=8 transverse fraction was **1.03993%**, exceeding the unchanged 1% limit. All three N=16 transverse checks passed, as did the N=16 successive timestep differences of **0.354%** and **0.190%**, both below 2% and nonincreasing. The failed coarse gate prevents promotion and the conditional N=32 and aligned challenges were not run.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 3.52% | 8.07% | 3.59% | 1.04% |
| N=16, 1x | 1.80% | 6.77% | 2.00% | 0.48% |
| N=16, 2x | 1.98% | 7.23% | 1.99% | 0.49% |
| N=16, 4x | 2.14% | 7.62% | 2.07% | 0.50% |

These are previously used synthetic development cases. The prior combined bounded-ghost control's N=16 4x pressure error was 11.53%; the link-wise candidate's 7.62% passes the fixed pressure limit in that case. Other metrics do not uniformly improve: at N=8 its velocity and pressure errors are higher than the control's 3.10% and 7.57%. Three N=8 and nine N=16 pressure links per plane use the declared local halfway fallback because the next inward node crosses a wall. That fallback does not enforce pressure at their exact geometric intersections; no true-cap surface-pressure measurement is claimed.

The cap ledger uses actual reconstructed incoming populations. Across the four cases, absolute final-minus-initial mass plus outward cap transfers, without numerical-source subtraction, was at most `2.26e-16` of initial mass. Net wall and collision contributions separately remained below `2.75e-19` and `3.62e-19`; both rest-population adjustments alter the discrete trajectory, and these checks are not a continuum-energy or general conservation proof.

The [independent audit](evidence/pressure-oblique-link-closure-audit.json) rebuilt full 3D first and terminal updates, including stored pre-collision states, incoming pressure populations, wall/collision adjustments and the first and last eight-column ledgers. It independently recomputed reference errors and checked the saved prior-control reports against their pinned run. Its largest reconstructed population difference was `3.13e-17` and largest ledger difference `7.95e-23 kg`. The audit reuses the previously audited wall geometry and link inventory and does not replay all intermediate timesteps; every-step validity checks came from the forward runs.

Four forward processes took 3.54 s total with maximum child RSS 107,740 KiB; the measured audit took 2.67 s and 115,148 KiB peak child RSS. An attempt to measure the audit with `/usr/bin/time` failed because that executable was absent; the successful Python measurement and the failure record are retained. The [run record](evidence/pressure-oblique-link-closure-run.json), [resource record](evidence/pressure-oblique-link-closure-audit-resource.json), [archive record](evidence/pressure-oblique-link-closure-archive.json) and [verified supplement](../data/direct-flow-validation/pressure-oblique-link-closure.tar.gz) preserve the candidate states, pre-collision states, ledgers, reports, source snapshots and logs. Earlier archives retain input fixtures and controls; selected snapshots do not capture the complete dependency closure.

No production solver was changed. No GPU, anatomical, patient-specific or clinical validity follows from these synthetic results.
