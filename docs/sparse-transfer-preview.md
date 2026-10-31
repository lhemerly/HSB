# Compact transfer preview and single-solve coupling

`PressureState::preview_next_transfer` reads the committed compact state and
reconstructs the port transfers that the next CPU streaming step will use.
For this solver, streaming reads the previous populations before the new
pressure target is written to the ghost cells. The preview therefore does not
depend on that target. It does not calculate collision, validate a target or
produce a state that can be committed. It rejects staged states, cancellation
and clocks that cannot advance.

`MultiscaleState::trial_cpu_preview` uses those transfers to advance the
closed 0D/1D circulation, then runs the final-pressure 3D trial once. Before
commit it checks the preview against the actual transfers, pressure residual,
global mass balance, collision budget and solver acceptance. Cancellation or
failure leaves the original joint state unchanged. The original `trial_cpu`
remains the default and performs a separate old-pressure probe first. The
preview variant does not validate that discarded trial, so the two paths can
reject different invalid candidates; equality on accepted fixtures does not
establish identical rejection behavior.

The preview does not make the coupling implicit. The pressure written at this
step changes ghost populations used by later streaming; rerunning the current
step with another target cannot change the already determined transfer. The
solver remains staggered, and its temporal coupling accuracy, general
boundaries and interface energy balance still need independent validation.

On the fixed synthetic 12³ aligned-channel case, three separate processes per
path each advanced 123 steps. Their saved per-step histories and final
checkpoints were byte-identical. An independent scalar audit reconstructed
696 pressure links at each port and matched both previewed mass transfers.
Median measured coupled-trial times were 177.3 ms for the original path and
97.8 ms for the preview path, approximately 45% lower on this machine and
fixture. These are small, single-machine CPU measurements, not end-to-end
clinical-system or GPU performance. The
[verification record](../../validation/sparse-transfer-preview-verification-v2/verification.json)
checks the source snapshots, process records, outputs and a repeated audit;
the selected snapshots do not include the full dependency closure.

Focused tests also cover differing target pressures, nonuniform populations,
fractional nodes, both collision modes, split transactions, checkpoint resume,
cancellation and work limits. The oblique boundary and lattice pressure
refinement failures remain open, and the feature is not anatomically or
clinically validated.
