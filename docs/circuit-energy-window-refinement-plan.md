# Energy accumulation window refinement

The preserved [unwindowed energy campaign](evidence/circuit-energy-failed.json)
failed the long-run balance gate in all nine cases, with a maximum residual of
0.002660 J. The fixed [0.2 s-window campaign](evidence/circuit-energy-window-02-failed.json)
reduced the maximum to 8.43e-6 J but passed every gate in only one of nine
cases. Both campaigns passed the independent terminal-cycle component work
comparisons. These are observed failures; do not change their historical gates
or infer that windowing by itself guarantees accuracy.

Before running a further comparison, fix two shorter maximum accumulation
windows, 0.05 s and 0.025 s, for all nine scenarios and both original
integration settings. Preserve the original 500-cycle inputs, fixed pressure
scale, output times, energy balance thresholds, separate reference step sizes,
volume and component-energy comparisons and resource budgets specified in the
[original plan](circuit-energy-plan.md). The reference still begins from each
new saved start of the last two cycles and does not independently reconstruct
the long equilibration. Record each campaign separately, including all failures.

For window sensitivity compare all final-cycle per-connection dissipations and
per-compartment signed activation integrals between the 0.05 and 0.025 s
standard runs, using `1e-8 J + 1e-4*max(abs(two values))` per component. This
additional check does not replace any original gate. A passing refinement is
only evidence for these synthetic cases and settings, not a general error
guarantee, patient or intervention validation, 3D power balance, or proof of
why the unwindowed solver failed. No upload, patient data or publication.
