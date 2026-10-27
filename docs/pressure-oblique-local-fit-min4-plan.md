# Four-neighbor local-fit follow-up

The prior fixed six-neighbor, three-grid-spacing protocol rejected the saved
N=8 and N=16 fixtures before solving: independent geometry found one ghost with
five neighbors at N=8 and four ghosts with four or five at N=16. This result is
retained. Test a separate, explicitly post-rejection follow-up using a minimum
of four neighbors: the three-coefficient affine fit has at least one redundant
sample, while the two-coefficient wall fit has at least two. This is not an
independent holdout, and the reduced redundancy may worsen robustness. It does
not retroactively change the six-neighbor protocol or justify general use.

Use the previous local-fit plan unchanged except the minimum stencil size is
four. Preserve the same radius, maximum twelve, distance weights, deterministic
ordering, rank and condition checks, wall formulation, input data, all prior
accuracy, positivity, Mach, timestep and ledger gates, independent audit and
follow-up requirements. Report stencil counts, conditions and coefficient
magnitudes; do not tune them after inspecting results. Even a pass on these
reused synthetic cases is insufficient for production, general geometry, GPU
or clinical acceptance. Assemble in tmpfs, retain at most 10 MiB, and start
only with at least 8 MiB workspace free.
