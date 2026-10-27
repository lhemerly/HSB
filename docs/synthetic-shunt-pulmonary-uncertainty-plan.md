# Synthetic shunt comparison with pulmonary load and RV uncertainty

Ask how two prescribed changes to a linear LV-to-RV shunt affect net and gross
shunt flow, pulmonary/systemic net flow ratio and sampled ventricular peak
pressures when pulmonary vascular load and RV peak elastance vary. This uses the
existing eight-compartment toy circuit, not patient calibration, a septal jet,
tissue repair or a treatment ranking. The numerical factor ranges below are
chosen to challenge the model, not claimed physiological distributions or
bounds.

Starting from the fixed nominal synthetic manifest, create the full 3×3 grid of
pulmonary connection 5 resistance factors 0.5, 4 and 10 and RV compartment 4
maximum-elastance factors 0.5, 1 and 1.5; preserve minimum elastance. Multiply
both directions of the pulmonary resistor equally. Systemic resistance, every
other parameter and each scenario's initial volumes remain fixed. Compare the
same baseline, fourfold-resistance and closed shunt within each scenario; no
physiological outcome is fixed between candidates. Retain directional cumulative
transfers to distinguish net, forward and reverse shunt flow. Do not infer a
clinical benefit from flow ratios or pressure changes.

Run each of the 27 combinations twice from the same original initial volumes,
using 500 cycles, 200 samples per cycle and the previously specified tolerances:
standard max step 0.004 s, rtol 1e-8, atol 1e-14 m³; refined max step 0.002 s,
rtol 1e-9, atol 1e-15 m³. Fix 1,000,000 maximum attempts per run (27 million
maximum attempts per request, within the 50 million comparison cap). Existing
numerical acceptance covers sampled positivity, total-volume drift <=1e-9,
cycle waveform difference <=0.005 with 1 mL floor, per-interval transfer
balance and directional nonnegativity. A failed or rejected run is retained and
its comparison is not presented as accepted.

For each passing standard/refined pair require final-cycle volume samples to
agree within 1e-11 m³ + 1e-4*max(|V|). Require last-cycle net, gross-forward and
gross-reverse mean flows on each original connection to agree within
1e-10 m³/s + 0.002*max(|Q|); sampled LV/RV maxima must agree within 1 Pa +
0.002*max(|p|). The fixed independent Python reference reimplements all
pressure laws and resistance branches in mL and mmHg and integrates the last
two cycles from the saved standard start, using RK4 steps 0.0005 and 0.00025 s.
Require the reference refinements and the finer reference versus standard to
satisfy 0.01 mL + 1e-4*max(|V|) at every saved sample. This is a terminal-cycle
reference, not independent reproduction of 498-cycle equilibration.

Reconstruct volume, flow transfer, directional counts and node balance from
raw bundle traces and verify scenario/candidate mappings, source/input/output
hashes. Summarize only metrics for pairs passing every applicable numerical and
reference check; preserve failures and show numerical margins. Report signed net
shunt, separately integrated forward/reverse, systemic and pulmonary flows, the
pulmonary/systemic net flow ratio with an explicit 1e-8 m³/s denominator floor,
and sampled LV/RV pressure ranges. Compare each candidate with its own scenario
baseline; describe ranges as those of the chosen finite scenario grid, not
probability intervals or clinical thresholds.

Per process <=120 s and 2 GiB RSS, total <=1800 s, outputs <=1 GiB. Preserve
exact binary, versions, source snapshots, manifest, logs, complete bundles and
all failed runs. No patient data, clinical inference, anatomical repair, GPU or
3D flow validation and no upload are included.
