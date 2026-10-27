# Chamber-elastance actions across synthetic pulmonary-load scenarios

Exercise the version-2 action comparator on two previously defined synthetic
pulmonary/RV scenarios, p05_r1 and p10_r1, with their original initial volumes,
parameters and 500-cycle schedules. Compare each baseline against three
separate actions: an 0.8 multiplier of both LV elastance bounds, a 1.2
multiplier of both LV bounds, and the existing fourfold shunt-resistance
restriction. Keep all other parameters, activation timings, connections and
initial volumes the same within each scenario. These factors are illustrative,
not physiological bounds or clinical interventions.

Run the eight scenario/action states with gross directional transfers, using
standard and refined configurations exactly as in the prior synthetic
pulmonary-load plan (200 samples per cycle, standard rtol 1e-8 / atol 1e-14 m³
and max step 0.004 s; refined rtol 1e-9 / atol 1e-15 m³ and max step 0.002 s;
1,000,000 maximum attempts per run). These local research jobs exceed the
stricter stateless service attempt budget and must not be represented as service
results. Preserve all statuses and withhold comparisons for failed runs.

Apply the earlier fixed numerical and refinement gates: total-volume drift
<=1e-9, cycle waveform difference <=0.005 with 1 mL floor, all interval node
balances and directional nonnegativity, standard/refined final-cycle volumes
within 1e-11 m³ + 1e-4*max(|V|), each net/gross mean flow within 1e-10 m³/s +
0.002*max(|Q|), and LV/RV sampled peaks within 1 Pa + 0.002*max(|p|).
Independently reimplement pressure laws and resistor/valve flows in mL and mmHg
and integrate the last two cycles from each saved standard state with RK4 steps
0.0005 and 0.00025 s; require both refinement and agreement with standard within
0.01 mL + 1e-4*max(|V|) at every saved sample. This reference does not reproduce
the preceding 498 cycles. Independently reconstruct final-cycle sampled LV and
RV pressure-volume work with each action's own pressure law; require agreement
with sensitivity outputs within 1e-10 J and standard/refined differences within
1e-4 J + 1%*max(|work|). Report sample closure mismatch and avoid clinical
interpretation or candidate ranking.

Use at most 120 s and 2 GiB RSS per process, 1800 s total, 1 GiB retained
outputs and >=100 MiB workspace free before starting. Retain exact executable,
inputs, source snapshots, checksums, logs, outputs, failed cases and audit.
No patient data, independent anatomical cohort, GPU or 3D validation is implied.
