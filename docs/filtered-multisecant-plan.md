# Filtered multisecant coupling experiment

The [preCICE acceleration guidance](https://precice.org/configuration-acceleration)
recommends filtering nearly linearly dependent history columns in its
quasi-Newton coupling. Heart's existing experimental multisecant solver uses
regularized normal equations instead and does not filter dependent columns.
Both approaches are distinct; adopting a filtered least-squares method does not
make this implementation equivalent to preCICE.

Add a separate, opt-in experimental strategy using twice-reorthogonalized
modified Gram–Schmidt, discarding residual-difference columns whose remaining
norm is too small relative to their original norm. Solve the remaining triangular
system, bound the resulting update exactly as for the existing strategy, and
fall back to the under-relaxed update when no usable history remains. Preserve
all convergence and physical acceptance checks and leave the existing strategy
unchanged. Test independent and nearly dependent columns, finite output,
update bounds, cancellation, and the existing stiff two-mode fixed-point
fixture. Then run the finite-strain coupled fixture and regression tests.

This experiment uses only the current step's history, one displacement data
field, and no time-window reuse or multi-field preconditioning. Synthetic
results are not evidence of full-pipe convergence or external solver agreement.
