# Separately specified finer 1D-vessel follow-up

Freeze before running this follow-up. The earlier 16/32/64/128-cell study
passed each individual synthetic mass and reference check, and its port error
against the linear reference decreased, but the predeclared 64-to-128 phase
difference was 0.01315, exceeding the fixed 0.01 limit. That campaign and its
failure remain unchanged; this is a separate, finer experiment.

Use the same frozen 24³/492 channel, linear reference, material, circulation,
port setup and 0.12 s as the failed study. First replay its 128-cell case at
maximum 1D/circuit step 0.000125 s and require exact history and final field.
Then run 128, 256 and 512 vessel cells at maximum step 0.000025 s, with the
network's normal CFL protections active. Require all three to report exactly
10 accepted and 10 attempted 1D steps for every lattice step, establishing the
same substep schedule for this case; otherwise fail this control rather than
calling it a pure spatial study. Compare the 128-cell small-step and replay
control port flows at all four phases and require their maximum normalized
difference <=0.01, quantifying 1D time sensitivity.

Retain the prior per-step positive volume, Mach, pressure roundtrip, probe,
channel/global mass and collision-source gates and the <=0.05 normalized
pressure, channel-flow and port-flow errors against the *same linear reference*.
For the three fixed-substep cases require port-flow reference error to strictly
fall at each refinement. Require the maximum normalized phase difference across
both ports for 256-to-512 cells <=0.01 and no greater than 128-to-256 cells.
Normalization remains the earlier `1e-7 m³/s`; do not change tolerances after
observation. The linear reference's delayed-wave inversion margin and nonlinear
model discrepancy remain limitations. No result can retrospectively pass the
original failed gate.

Preserve exact source, binaries, all reports and failed runs; audit field and
vessel mass, pressure laws, signed transfers, resource limits and all gates
independently. Validate relevant tests and strict Clippy on Rust 1.88 and 1.99.
Bound each process to 120 s and 2 GiB RSS, the campaign to 1800 s and output
to 1 GiB. This synthetic study does not establish general or clinical accuracy,
GPU coupling, moving-wall physics, or resolution of the original Beltrami gate.
