# Centered-population f32 CPU experiment

This plan was fixed after the f64 evolution experiment and before this candidate
was implemented or executed. The f64 result indicates that arithmetic in the
f32 evolution contributes materially to pressure error in the tested cases.
This experiment tests a storage formulation intended to reduce cancellation;
it does not change the production solver or the failed benchmark.

For an unforced periodic D3Q19 lattice, store `g_q = f_q - w_q` in f32 instead
of f32 `f_q`. Use the existing f32-rounded weights, and use
`delta_rho = sum(g) + (sum_f64(w)-1)` with the fixed weight-sum correction.
Momentum is `sum(c_q*g_q)`, since opposite weights are equal. Reconstruct
`rho=1+delta_rho`, and calculate the shifted equilibrium directly as
`g_eq = w*(delta_rho + rho*(3*c.u + 4.5*(c.u)^2 - 1.5*u.u))` to avoid
subtracting two near-equal f32 numbers. Stream and collide `g` as in the
existing BGK update. Seed `g` by subtracting each stored f32 weight from the
corresponding exact archived f32 initial population; output f64 `w+g` and f64
physical moments so the saved state can be compared without an additional f32
sum. This is algebraically the same unforced lattice model in exact arithmetic,
but uses a different sequence of f32 operations and a different state encoding.

Test the same nine inputs as the f64 diagnostic: original N=16 and the two
N=24 holdout variants, each at nominal, twice and four times the step count.
Use four CPU threads. Compare each final pressure and velocity against the
corresponding f64 reference with f32-rounded weights, normalized by the
analytical pressure/velocity norm. The fixed target is **at most 1% pressure**
and **0.5% velocity** relative difference for every case. Require finite
populations, positive density, peak lattice Mach <=0.15, relative mass drift
<=0.002, child peak RSS <=2 GiB, each run <=120 seconds, whole campaign <=1800
seconds and output <=1 GiB. Before the full runs, independently compare a
complete single step against the f64 reference from the same f32 seed, with
maximum absolute population difference <=2e-7. Preserve every result and
failure. This is an exploratory candidate on already-observed cases, not a
held-out validation or general flow acceptance.

Independently reconstruct all final moments, check baseline hashes and report
the original and candidate errors against the same analytical solution. If this
candidate passes, a separately predeclared CPU/GPU parity and new-case test is
still required before considering a production change. The original failed
benchmark, wall and forcing implementations, and general initializer stay
unchanged. No claim is made about GPU precision or clinical applicability.
