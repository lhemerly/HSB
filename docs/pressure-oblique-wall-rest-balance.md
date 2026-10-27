# Local rest-population balance for interpolated wall links

The [fixed experiment](pressure-oblique-wall-rest-balance-plan.md) adjusts each affected cell's rest population before collision by the negative of its interpolated wall-link mass change. The rest direction has zero lattice momentum. The adjustment therefore preserves the modified incoming momentum while cancelling the cell's wall-induced population-sum change to floating-point precision. It is an experimental numerical correction, not a derived biological or complete wall-energy model.

**The corrected candidate failed the fixed overall stage.** Its four cases passed the existing storage/port/collision mass-ledger residual and the individual velocity and cap-flow checks. N=8 exceeded the 1% transverse limit, and N=16 at 4x exceeded the 10% pressure limit. N=16 successive timestep differences were 0.36% and 0.64%: each is below 2%, but the second increased, failing the nonincreasing requirement.

| Case | Velocity error | Pressure error | Worst cap-flow error | Transverse fraction | Relative ledger residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| N=8, 1x | 3.10% | 7.57% | 2.59% | 1.05% | 1.74e-16 |
| N=16, 1x | 1.88% | 6.22% | 2.03% | 0.48% | 8.13e-17 |
| N=16, 2x | 1.90% | 7.54% | 1.86% | 0.49% | 3.23e-17 |
| N=16, 4x | 1.73% | 11.74% | 1.25% | 0.51% | 1.42e-16 |

The ledger residual above is final minus initial interior mass plus outward port transfers, minus the separately recorded collision mass change, divided by initial mass. It does **not** subtract a wall term. The maximum per-cell remaining wall imbalance was `1.74e-18` population units; cumulative net wall mass divided by initial mass was at most `2.19e-20` in magnitude. The correction is not negligible: its accumulated absolute magnitude divided by initial mass ranged from `1.16e-4` to `1.16e-3` in these cases. The cumulative collision mass change was also nonzero, ranging from `2.26e-6` to `4.12e-5` of initial mass. Thus the residual is an accounting check with collision source reported, not proof of a fully conservative coupled physical model.

Compared with the uncorrected interpolated-wall control, the correction removes the observed net wall source but changes the trajectory and generally increases pressure and transverse errors. All twelve runs completed their every-step positivity and Mach checks. Because the fixed stage failed, the conditional N=32 and aligned follow-ups were not run and the method has not been promoted.

The [independent audit](evidence/pressure-oblique-wall-rest-balance-audit.json) rebuilds wall and cap stencils and independently reconstructs the first and terminal full-3D steps, local rest adjustment, ghost conditions and last six-column ledger. It separately checks cumulative raw, rest and net wall contributions, mass residuals and analytical metrics. The largest first/terminal population discrepancy was `4.86e-17`, last-ledger discrepancy `5.03e-22 kg`, ghost-pressure discrepancy `2.75e-8 Pa`, and ghost-velocity discrepancy `1.23e-10` lattice units. Both control endpoints exactly match their pinned earlier f64 states. The audit does not independently replay every intermediate step.

Twelve forward processes took 11.65 s with maximum process RSS 106,904 KiB; the audit took 3.68 s with reported peak RSS 687,728 KiB. The [run record](evidence/pressure-oblique-wall-rest-balance-run.json) and [verified archive](evidence/pressure-oblique-wall-rest-balance-archive.json) preserve stencils, states, complete ledgers, scripts and logs; source snapshots do not cover the full dependency closure. These are reused synthetic planar cases, with no anatomical, GPU, patient-specific or clinical validation.
