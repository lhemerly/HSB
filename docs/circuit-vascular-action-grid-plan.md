# Vascular compliance actions across synthetic pulmonary-load scenarios

Run the two previously used p05_r1 and p10_r1 eight-compartment scenarios,
with unchanged initial volumes and 500-cycle plans, against three distinct
candidates: aortic compartment-1 compliance multiplied by 0.5 or 2, and the
existing fourfold shunt-resistance restriction. All other parameters and
connections stay fixed. These are illustrative numerical model changes, not
physiological bounds or validated repairs.

Use the same standard/refined configurations, directional transfer accounting,
resource budgets and frozen volume, flow, pressure, conservation, cycle and
independent terminal-cycle RK4 gates as the prior chamber-action grid. Extend
its pressure-volume checks to LV, RV and the altered vascular compartment,
using each candidate's own pressure law and the same `1e-10 J` reconstruction
and `1e-4 J + 1%` standard/refined bounds. Check the independently reconstructed
vascular sampled pressure range against the saved summary and report the
pressure discrepancy that would result from using the original compliance on
the scaled candidate's saved volumes; require a discrepancy above 1 Pa to show
the test can distinguish the two laws, not as a physiological threshold. Vascular work on a nearly closed cycle
may be very small and should not be used to infer clinical pumping work.

Reuse the same independent mL/mmHg RK4 implementation with the explicit
compliance action; it starts from each saved state after 498 cycles, not from an
independent full equilibration. Retain all failures and avoid patient claims,
causal treatment claims or ranking. Use local research budgets and preserve
input, executable, selected source snapshots, complete bundles, logs, reference
traces and hashes; no GPU or 3D validation is implied.
