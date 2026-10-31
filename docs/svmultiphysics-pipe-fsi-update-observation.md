# Observing coupling update sizes

The pipe probe logs the maximum absolute change in the interface displacement
guess between successive coupling iterations divided by the previous
iteration's maximum displacement residual. This describes the actual preceding
update; the first iteration has no ratio. Zero residuals, nonfinite values or
mismatched dimensions produce no ratio.

The ratio is diagnostic only. A value near a configured cap can suggest the
cap is active, but does not prove clipping: an unconstrained update could also
have that size. It does not change a solve, a work budget or an acceptance
gate, and it does not establish physical or clinical accuracy. Frozen binaries
from earlier runs predate this instrumentation.
