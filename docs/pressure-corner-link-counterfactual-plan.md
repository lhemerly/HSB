# Eight-link numerical counterfactual

Use the saved aligned x-phase-zero, y-phase-`−0.23` CPU states at 363, 726 and
1452 steps. The prior analysis found eight original-fluid pull links that
differ from the corresponding unshifted-wall case. Replay each saved state in
an independent f64 implementation twice: once unchanged and once with just
those eight incoming links redirected to the unshifted case's dense-source and
population identities. Keep the shifted case's compact domain, pressure
nodes, fractions, pressure schedule, populations, coefficients and every
other source link identical. The shifted domain contains all requested
unshifted sources for this x phase. The extra pressure nodes remain allocated
and updated; this is a deliberately constructed numerical counterfactual, not
an admitted production topology or a physical wall model.

Before running, require the unchanged f64 replay to agree with the saved f32
CPU central velocity and mean-free pressure within 1% of their analytic norms
at every step count, and require all six replays to retain positive finite
sampled populations, sampled Mach <=0.15 and relative storage-aware mass
residual <=1e-8. Require independent reconstruction of the eight source
overrides, first f64 step and selected final transfer ledger. For the
counterfactual, apply the same central analytic velocity <=5%, pressure
<=10%, both port-flow errors <=10%, transverse <=1%, and timestep-sensitivity
gates from the frozen experiment: successive velocity changes <=2% of the
reference norm, with the second no larger than the first. Report all failures,
changes relative to the unchanged f64 replay and both individual port flows.
Any changed pressure-node coupling or dynamic effect is part of the tested
link intervention; a pass would still not prove general or anatomical accuracy.

Check the existing sweep and scalar-audit hashes, archive input and code
snapshots and exact changed links. Preserve compressed first/final f64
populations and full per-step ledgers for all replays. Limit each process to
180 s, 2 GiB RSS and 100 MiB per file, campaign to 1800 s and output to
16 MiB. Check available workspace disk before each process and stop before
starting another if less than 24 MiB is available; use bounded in-memory scratch.
No GPU, patient, anatomical or clinical result is implied.
