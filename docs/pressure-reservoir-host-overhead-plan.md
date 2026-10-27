# Coupled pressure-channel host-overhead experiment

Freeze this plan before changing the implementation. The previous matched
study shows that the one-step Vulkan path spends significant wall time in
setup and in a measured readback interval that also includes CPU decoding and
validation. It separately evaluates all channel fields to check only two
pressure planes. Keep both GPU trials per coupled step, their independent
acceptance checks and complete population readback. Do not change numerical
formulas, precision, reductions, cancellation or transaction behavior.

Experimentally avoid reconstructing interior fields for the pressure-plane
residual, and combine the GPU host passes that validate populations, compute
interior mass and calculate the initial maximum speed. Preserve the order of
mass summation and the same validity checks. Compare the frozen original and
new executables on the saved 12³/123 and 24³/492 reversed-flow states, on CPU
and explicit hardware Vulkan. Run two alternating matched repetitions per case
and backend; measure complete process wall and component timings, GPU identity,
RSS, sampled device-wide VRAM and buffer allocation. Every candidate CPU and
Vulkan run must reproduce the corresponding frozen original full step history,
initial/final population hashes and per-step collision ledger exactly. Report
any failure; a performance improvement is not an acceptance requirement.

Test boundary-plane results against the original full-field calculation on a
nonuniform valid state and invalid pressure input. Retain hardware GPU split,
checkpoint, source-budget, cancellation and rejection tests; run focused tests,
strict Clippy and formatting on Rust 1.88 and 1.99, and a workspace check.
Independently compare the saved history/field hashes and report the validation
and resource results. Use the existing per-process 120 s, 2 GiB RSS, 128 MiB
GPU buffer, 1 GiB free VRAM, 1 GiB output and 1800 s campaign limits, and stop
runs on sampled memory violations. An unchanged result or performance
regression remains an observed result. This does not resolve the original
Beltrami failure, anatomical/clinical validation, or device-resident coupling.
