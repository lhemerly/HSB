# Fixed synthetic collision-source comparison

Fix this protocol before the run. Reuse the already observed three-port,
two-compartment fixture from `tests/sparse_multiscale.rs`, including the
legacy-generated initial populations reimported at time zero, the 0D/1D
circulation, grid, timestep, pressure values and four coupled steps. Run the
legacy and existing opt-in rest-mass-corrected collision modes from byte-identical
initial populations and identical circulation. This is a comparison on the
same development fixture, not a new anatomical or independent holdout case.

Run each mode once as a four-step uncapped transaction, once as four separate
one-step uncapped transactions, and once under the original `1e-8` relative
absolute collision-source limit. Record any capped failure and its completed
step count; do not relax the limit or relabel failure. Check exact population,
reservoir-volume and collision-ledger equality between the four-step and split
uncapped runs. Record each mode's per-step transfers, collision terms, reservoir
and circulation volumes, pressure targets, ledger residuals, network work and
every initial/final population. Preserve the initial state and all failures.

Independently reconstruct all four steps from the saved f32 populations,
known analytic 6×6×5 mask, D3Q19 offsets and weight constants, without calling
the Rust solver or its compact source map. Verify every interior/port link,
per-port transfer, aggregate collision mass and interior mass, cap pressure,
circulation source-volume and closed-system mass ledger. For each reconstructed
mass quantity use an absolute error limit of `1e-12` times initial interior mass;
use `1e-5 Pa` for cap pressure. The existing solver limits remain 0.15 Mach,
`1e-8` relative interior mass residual, `1e-9` relative combined-system mass
residual and `1e-5 Pa` pressure residual. A numerical accounting pass is
separate from the capped collision-source result.

Each local CPU process is bounded to 120 s wall time and 2 GiB peak RSS; outputs
are bounded to 32 MiB with at least 1 GiB free. Snapshot selected sources, code,
binary, logs and SHA-256 hashes; do not overwrite an earlier run. No hardware GPU,
patient data, publication or remote compute. Passing this comparison does not
prove pressure accuracy, temporal convergence, arbitrary anatomy or clinical
validity. The old failed legacy gate remains failed.
