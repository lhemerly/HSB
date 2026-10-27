# Compressible channel reference refinement follow-up

The first compressible diagnostic completed all cases but failed its declared
convergence check at the 363-step sound speed: 32-to-64 axial differences were
2.70e-6 normalized pressure and 1.13e-5 normalized flow, above the predeclared
1e-6 and 1e-5 thresholds. Preserve that outcome, its source snapshot and all
three observed cases. Do not interpret its apparent sensitivity trend as a
causal explanation.

For the same three physical cases and unchanged phase normalizations and
limits, run a separately recorded finer check. Compare base
`J=128, M=64, 128000 maximum RK4 steps` to `J=256, M=64, 128000` for axial,
`J=128, M=128, 128000` for transverse modes, and `J=128, M=64, 256000` for
time. Require each difference <=1e-6 normalized pressure and <=1e-5 normalized
flow at every phase; check conservation and passive energy with unchanged
1e-9 tolerances. This does not retroactively pass the prior failure or the
frozen lattice coupling gate. Only if the new reduced reference converges may
its pressure/flow sensitivity be compared with the previously saved lattice
outcomes; even then it is a simplified compressible model, not proof of the
cause of a 3D numerical error. Record all failures, input, source and binary
hashes, memory and wall time. Keep the existing per-process 120 s, 2 GiB and
campaign 1800 s, 1 GiB budgets and use no patient data.
