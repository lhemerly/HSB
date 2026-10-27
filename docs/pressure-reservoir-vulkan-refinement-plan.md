# Vulkan coupling refinement and performance follow-up

Freeze this follow-up before implementation. The previous Vulkan study covered
8³ and 12³; the 24³ reversed-flow CPU holdout and its reference were already
observed. Preserve all earlier failures and results. Replay the exact saved
reversed-flow 12³/123 and 24³/492, 984 and 1968 initial populations on both
CPU and explicit hardware Vulkan, with the same two compliant reservoirs,
pressure gauge, corrected collision mode and 1e-8 cumulative source budget.
These are matched backend checks, not independent physical data. Record full
trajectories and final fields, setup/upload, solve, readback, device time,
end-to-end wall, peak RSS, buffers, sampled VRAM, device identity and hashes.

Require both backends to satisfy every original holdout step, mass, pressure,
source and reversed-flow check. At all four frozen phases require both reservoir
pressures, pressure difference and both port flows to match the converged
reference within 0.1 of the original pressure/flow normalizations. Require
24³/492 maximum phase pressure and flow errors to be strictly below 12³/123
on each backend. For each backend require the final 24³ 2x-to-4x pressure
and outlet-flow differences <=0.02 and <= nominal-to-2x differences. At each
case require CPU/Vulkan maximum phase pressure, flow, final pressure and final
velocity L2 differences <=0.01 under the original normalizations. Require
current CPU initial/final population hashes and entire recorded histories to
match the saved CPU holdout. A failed GPU trend remains a failure even if CPU
passes; no thresholds may be changed after observation. Report any difference
between f32 GPU and CPU collision ledger. Do not claim general GPU coupling,
patient or clinical accuracy, or resolution of the legacy/Beltrami failures.

Use a 120 s and 2 GiB per-process limit, 128 MiB max allocated GPU buffers,
and >=1 GiB free VRAM, checking and stopping a GPU run if monitored device
headroom falls below the limit. Campaign <=1800 s and output <=1 GiB. Capture
failed cases and independently audit saved fields, per-step mass/pressure,
source budgets, reference accuracy, parity and sensitivity.
