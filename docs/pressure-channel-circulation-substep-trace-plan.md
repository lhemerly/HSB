# Verify the 1D substep schedules in the finer follow-up

Freeze before instrumentation. The finer 128/256/512-cell study recorded ten
accepted and ten attempted 1D steps for every lattice step. Counts alone do
not prove that the durations were identical: a CFL-limited sequence could use
different durations and still have ten steps. Treat the earlier fine-study
verdict as provisional on this point; retain its original files and results.

Record the complete accepted 1D substep durations for network advances of at
most 64 steps. For a longer advance report the trace as unavailable, never as
a partial trace, to bound added memory. This observation must not change the
solver updates, cancellation, budgets, fluxes or prior results. Add tests for a
short trace and the bounded long-advance behavior.

Replay the 128-cell 0.000125 s control and the 128/256/512-cell 0.000025 s
cases from the earlier fine-study plan. Require the control and all three
candidate cases to reproduce the corresponding prior full histories, after
removing only the newly recorded trace field, and final channel fields exactly.
For all 492 lattice steps require complete ten-element traces, each duration
positive and <=0.000025 s, their sums equal the physical network interval
within 1e-15 s, and the durations match bit-for-bit among the three small-step
meshes at the corresponding lattice step. Recompute all original reference,
refinement, mass and collision gates without changing thresholds. Independently
audit the saved trace arrays, prior history/field identity and original gates;
report evidence integrity separately from the scientific verdict. Retain the
original 16/32/64/128-cell campaign failure.

Require relevant tests, strict Clippy on Rust 1.88 and 1.99, and the prior
resource limits: 120 s and 2 GiB RSS per process, 1800 s and 1 GiB output per
campaign. This is a synthetic schedule and sensitivity check, not independent
nonlinear, anatomical or clinical validation.
