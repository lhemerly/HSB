# Synthetic pressure-reservoir precision diagnostic plan

Fix this investigation before running it. The archived corrected-initializer
campaign fails its pressure sensitivity trend; retain that failure and its
criteria. The changing timestep also changes lattice relaxation. Determine
whether f32 arithmetic materially contributes to the observed trend without
asserting that higher precision is an independent physical reference.

Implement a separate CPU f64 version of the same centered D3Q19 pull-stream,
stationary y bounce-back, periodic z, collision and pressure-reconstruction
scheme. Start from the exact saved f32 populations for N=16 and 363, 726, 1452
steps. Preserve the stored f32 weights converted to f64 and the original f32
relaxation and per-step pressure target conversion. Accumulate and evolve the
populations and reservoir volumes in f64; apply the same outward link-plane
transfer and compliant reservoir equations. No pressure-tolerance relaxation,
production solver change, anatomical data, or GPU coupling is involved. For
one-step exchange compute transfers from the old state before reconstructing
boundary populations with the updated reservoir pressure, which is the same
staggered scheme as the archived campaign.

Compare the four frozen reference phases and the full common physical-time
endpoints at the 363-step times between f64 and each archived f32 case. Report
the maximum pressure-difference discrepancy normalized by the initial
pressure difference, and link-flow discrepancy normalized by the existing
reference peak phase flow. Require all saved f64 populations and volumes finite
and positive, Mach <= 0.15, and the closed mass ledger including collision
change within 1e-9 of initial total mass on every step. Require f64 versus f32
normalized phase discrepancies <=0.005 for pressure and flow as a diagnostic
consistency check; if failed report it. Record the f64 sensitivity values using
the original 0.02 bound and non-increasing criterion separately. Passing this
comparison does not revise the failed original gate or establish general
coupling acceptance. Save raw trajectories, source/binary hashes, resources,
per-step ledgers, and failures, with process limits 120 s and 2 GiB and total
1800 s and 1 GiB output.
