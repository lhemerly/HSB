# 1D-vessel spatial refinement in the synthetic multiscale coupling

Freeze before running new cases. The previous 24³/492-step, reversed-flow
3D/0D/1D comparison passed its fixed linear-reference limits with a 16-cell
1D vessel, but its largest normalized port-flow error was 0.02708 on the
`1e-7 m³/s` scale. The vessel discretization was not refined. Retain the
original strict orientation failure, all failed reference approximations and
all prior solver evidence. The accepted wavefront-corrected reference remains
linearized and has limited delayed-decay inversion margin.

Hold the saved 24³ channel initial populations, 492 lattice steps over 0.12 s,
1D/circuit maximum step of 0.000125 s, material, boundary and circuit parameters
fixed. Run independently initialized 1D vessel meshes of 16, 32, 64 and 128
cells. Use the existing CPU transaction, same network options, checkpoint and
collision correction. At the same four frozen phases measure both reservoir
pressures and pressure difference, both signed channel rates and both 1D
outward port rates. The previously observed 16-cell run must reproduce its
full step history and final field exactly. Compare all cases to the previously
frozen wavefront-corrected linear reference; no new fitting or normalization.

For each run require the earlier per-step positive volume, Mach, pressure,
probe, channel and combined mass, and accumulated collision-source checks, and
require maximum normalized pressure, channel-flow and vessel-flow errors each
<=0.05 using pressure scale 0.483 Pa and flow scale `1e-7 m³/s`. The 1D
port-flow reference errors must strictly decrease across 16, 32, 64 and 128
cells. At all four phases require the maximum normalized difference in the two
port flows between 64 and 128 cells <=0.01 and no greater than between 32 and
64 cells. These are fixed gates, not inferred convergence order. A failed
reference trend is retained even if every individual run passes conservation.

Preserve each field, 1D terminal cells, complete histories, checks, source and
executable hashes, failure output and process wall/RSS. Independently reconstruct
pressure, channel and 1D stored mass, port resistance, signed transfers,
collision ledger, normalized reference and refinement metrics. The audit must
report integrity separately from the scientific pass/fail outcome. Check feature
builds, relevant coupling/1D tests and strict Clippy on Rust 1.88 and 1.99. Use
at most 120 s and 2 GiB per process, 1800 s campaign and 1 GiB output. Do not
retune criteria after results. This experiment is synthetic and cannot resolve
nonlinear reference accuracy, arbitrary networks, anatomical/clinical validity,
GPU coupling, or the original Beltrami failure.
