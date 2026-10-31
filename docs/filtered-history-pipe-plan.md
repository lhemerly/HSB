# Filtered-history pipe comparison protocol

Compare `filtered_continuity_80_sequence` (fresh filtered history each step)
with `reused_filtered_continuity_80_sequence` (accepted-step filtered history
reused). Both use the converted svMultiPhysics pipe, backward-Euler Stokes
fluid, finite-strain solid, the same five `1e-4` steps, warm fluid solve, depth
6, filter `1e-3`, update limit `0.5`, 80 coupling iterations and work limits.
The sparse relative tolerance is `1e-11`; the solver checks each pressure row
against absolute `1e-10` and relative `1e-7`, and coupling displacement uses
an absolute `1e-9` limit with zero relative term.

Before starting either arm, freeze the exact source and binary, record input
hashes, preflight both modes and verify their configuration records agree except
for the declared coupling method and history-reuse field. Use distinct new
output directories and the same bounded wall-clock limit. For every accepted
step, independently audit solid and interface consistency, the final coupling
guess, boundary flux, weak continuity and fluid momentum. Record per-step
coupling and fluid iterations, all failures, timeouts and partial results. A
fair comparison requires the same starting state and accepted checks, and must
not discard a failed or unfinished arm. Preserve sources, logs and receipts.

A faster residual reduction would be evidence only for this configuration. The
upstream pipe's units, physical model, mesh, discretization and pressure gauge
still require reconciliation; neither arm constitutes cross-solver validation,
refinement evidence, a full cardiac cycle or clinical validation.

## Observed start

Both [fresh-history](evidence/filtered-history-pipe-fresh-preflight.json) and
[reused-history](evidence/filtered-history-pipe-reuse-preflight.json) full-mesh
preflights passed, with matching records except the declared history settings.
The [predeclared protocol](evidence/filtered-history-pipe-predeclared.json)
records hashes, limits and the eight-hour timeout for each arm. Both arms were
[confirmed running](evidence/filtered-history-pipe-start.json) from source
commit `bfc614f5fb1d3fc17b908936685128521741f1df`; no accepted step had been
recorded at that point. They run under shared load, so elapsed time is not a
controlled speed comparison.

## Interrupted partial results

Both runs were interrupted during step two. Each saved one solver-accepted
step. Both passed independent solid, interface, flux, row-wise continuity
and momentum checks. Each had a worst continuity row-to-limit ratio of 0.04751
and maximum displacement residual of 6.77e-10. The [audit results](evidence/interrupted-pipe-audits.json)
and [partial-run receipt](evidence/interrupted-pipe-sequences.json) record the
checks and log and trace hashes. The raw traces remain local. There is no completed comparison or conclusion
about the relative performance of the two methods.
