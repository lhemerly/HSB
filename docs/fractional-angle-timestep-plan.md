# Fixed-grid timestep sensitivity after the angle holdout

The atan(2/3), shifted-angle holdout failed its velocity-refinement gate while
space, timestep and relaxation changed together. Separately rerun the unchanged
synthetic geometry at fixed grids with 2x and 4x the original step counts,
keeping T=0.2 s, physical parameters, pressures, boundary policy and all masks
and selected nodes fixed. Use fractional pressure for N=16 and N=32, and the
previously rejected uniform-pressure control for N=8. Compare each fractional
case against its exact archived 1x state and against the 2x and 4x states. The
uniform N=8 follow-up checks only whether the new smaller-step trials satisfy
the original acceptance limits; the previously rejected 1x state remains
rejected. Changing dt also changes BGK relaxation, so this is a fixed-grid
combined timestep/relaxation sensitivity test, not a measured temporal order.

Before running, require for each backend and each fractional grid that both the
1x-to-2x and 2x-to-4x central-region velocity L2 differences, normalized by the
same analytical reference norm, are <=2%, and that the latter difference is no
larger than the former. Report mean-free pressure and per-port flow changes as
additional diagnostics without new accuracy thresholds. Apply the original
fine-grid velocity, pressure, flow and transverse gates to each N=32 rerun,
Mach <=0.15 and storage-aware mass residual <=1e-8 to all trials. Require the
same CPU/Vulkan population, velocity, pressure and per-step ledger limits as
the frozen holdout. An accepted smaller-step uniform control does not change
or erase the original Mach-limit failure. None of these fixed-grid comparisons
can make the frozen joint grid-refinement gate pass retroactively.

Keep source geometry and the bounded fraction policy exactly as in the holdout;
record and independently verify identical masks, node triples, pull sources,
intersection fractions, physical initialization, first f64 step, selected mass
ledger, final fields and analytical metrics. Verify the archived run/audit and
all input hashes, record per-process resources and failures, and retain
snapshots and logs. Use <=180 s, 2 GiB RSS per process, <=128 MiB GPU buffers,
>=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB output, and <=1800 s campaign.
This is a diagnostic on already observed synthetic geometry, not anatomical,
clinical, or independent physical validation.
