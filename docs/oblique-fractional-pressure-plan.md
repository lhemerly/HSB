# Experimental bounded fractional pressure boundary: fixed protocol

The oracle cap-location experiment only modestly improved the failed oblique
case and relied on a known gradient. Test a candidate that instead uses each
updated adjacent interior pressure and the prescribed cap pressure. For a cap
intersection alpha of the way from interior center to ghost center, define
p_ghost = p_interior + (p_cap - p_interior)/alpha and use that density in the
existing non-equilibrium reconstruction. This is a linear interpolation
condition on the chosen link, not a derivation of a generally accurate fluid
boundary; the adjacent density, velocity extrapolation and staircase walls
remain approximations.

Expose this only through a separately named experimental constructor with
explicit per-node fractions. The old axis-only and experimental diagonal
constructors retain exactly their present values and behavior. Accept finite
effective fractions in [0.25,1]; reject mismatched lengths, invalid or out-of-
range inputs, invalid topology and cancellation. The synthetic fixture computes
true cap intersections from the chosen fluid-to-ghost link, uses max(alpha,0.25)
to limit amplification to four, and reports every true/effective fraction and
clamp count. The minimum is an explicitly chosen numerical safeguard, not an
accuracy claim; clamped links do not impose the exact physical cap interpolation.
No general mapper or anatomical domain may use these fractions implicitly.

Implement the same f32 branch and operations on CPU and Vulkan. Fraction 1 must
reproduce the existing CPU and Vulkan populations bit for bit. Independently
test midpoint cap interpolation, invalid fractions and preservation of the
old axis/diagonal and rollback contracts. On the frozen diagonal synthetic
channel, preserve its exact original and augmented masks, nodes, pull sources,
seed, schedules and input parameters. Use the original cap pressures, not the
manufactured gradient oracle. Save each true and effective fraction. Independently
reconstruct intersection geometry, all fractions, seed, modified f64 first step,
second-step cap transfers/collision and final fields. Verify frozen baseline
hashes and compare with both frozen diagonal and oracle results.

Apply the unchanged original velocity, pressure, flow, transverse, refinement,
Mach, mass, CPU/Vulkan parity and resource gates. Additionally require the N=32
oblique candidate's velocity and worst port-flow errors each be no greater than
the frozen diagonal baseline; report all changes, even if improvement or the
original gate fails. The aligned alpha=0.5 case is not expected to reproduce
the old alpha=1 control; reproduce that separately in explicit tests. No gate
change will retroactively fix the archived failures. This experiment reuses
observed grids and is not independent accuracy evidence; no anatomical run.

Use <=180 s and 2 GiB RSS per process, <=128 MiB explicit GPU buffers, >=1 GiB
VRAM headroom, <=100 MiB/file, <=1 GiB output, and <=1800 s campaign. Preserve
source snapshots, binary and input/output hashes and any failed attempts.
