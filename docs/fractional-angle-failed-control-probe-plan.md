# Failed coarse-control diagnostic

The frozen angle/phase holdout's N=8 uniform-pressure control returned a
pressure trial acceptance error on CPU and Vulkan. The original fixture
committed before emitting trial diagnostics, so the saved failure does not
identify the failed acceptance quantity. Rerun only those two exact owned
synthetic cases with the identical masks, nodes, initial populations, schedules,
solver code and acceptance thresholds. Add diagnostic output immediately before
the unchanged commit, recording maximum Mach, initial mass and storage-aware
mass-balance residual for the one-step, two-step and full trials. Compare every
pre-trial input artifact against the failed run, preserve both errors and
outputs, and do not accept a rejected state or alter any threshold. This is a
post-failure diagnostic, not a replacement result or new accuracy gate.
Use the same process and resource limits; no patient or anatomical run.
