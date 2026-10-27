# Internal-wall channel mass ledger: fixed diagnostic

Reproduce the frozen N=16, half-time-step CPU barrier channel from its exact
saved initial populations, barrier bits, physical parameters and executable
source state. Record each of the 6,144 streaming/collision steps without
modifying the solver: reconstruct every pull-streamed population from the
committed state, fluid mask and reciprocal bounce-back links, then advance one
existing CPU trial step. Sum represented populations in f64 before streaming,
after streaming, and after collision, and record changes and cumulative totals.
Store before/after populations for fixed steps 0, 1, 1023, 3071 and 6143.
The final population file must match the frozen monolithic CPU trial bit for
bit. The mass at each saved snapshot, streamed mass, and its paired actual
one-step output will be independently reconstructed in NumPy, including all
19 directions, both internal and periodic barriers, and physical weights.
The cumulative stream and collision contributions must reconcile with the
frozen endpoint within 1e-9 lattice-mass units; each snapshot independently
reconstructed stream/collision mass must agree within 1e-9. Report signed and
absolute totals, maximum per-step discrepancies and resources. A failed replay,
ledger or audit remains failed; do not loosen limits.

The scope is the CPU run on this previously observed case; no statement is
made about all channels or the exact rounding term that causes collision mass.
The known comparison is the f32 rounded-weight/collision implementation; a
conservative rest-population correction remains only a candidate unless a
separately specified follow-up passes. Cap the process at 180 seconds and 6 GiB
address space, 100 MiB per output file. Preserve hashes, exact executable,
source snapshots and logs. No clinical, anatomical, GPU or general-flow
acceptance follows from this diagnosis.
