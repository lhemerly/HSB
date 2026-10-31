# Halfway-wall ablation of the link closure

The [predeclared ablation](pressure-link-wall-ablation-plan.md) replaces only
the wall-first interpolated reflected population with the local opposite
post-collision population. The baseline and ablation use the same regenerated
CPU fixtures, cap rule, rest corrections, timesteps and acceptance limits.
All eight runs completed. The baseline reproduces the previously published
four reference-error sets exactly.

| Case | Baseline transverse | Halfway transverse | Halfway velocity error | Halfway pressure error |
| --- | ---: | ---: | ---: | ---: |
| N=8, 1x | 1.040% | 2.498% | 7.142% | 13.410% |
| N=16, 1x | 0.476% | 0.898% | 5.732% | 9.352% |
| N=16, 2x | 0.490% | 0.971% | 6.394% | 12.034% |
| N=16, 4x | 0.500% | 1.004% | 6.659% | 13.236% |

The halfway arm fails velocity in all four cases, pressure in three, and
transverse flow in two under the existing 5%, 10% and 1% limits. Both arms pass
the recorded mass, wall-source, collision-source and local balance checks, as
well as the N=16 timestep-sensitivity rule. The halfway arm has 0.772% and
0.296% successive differences, compared with 0.354% and 0.190% for baseline.
Every-step positivity and Mach stops are from the forward run; the auditor
also checks terminal positivity.

An independent full-3D scalar reconstruction checks the first and final
population updates, pre-collision state, cap transfers and eight-column ledger
for each arm. The largest population difference is `3.13e-17`; the largest
ledger difference is `1.33e-22 kg`. It recomputes the reference metrics, checks
the retained output hashes and verifies that the variant differs from the
original source in exactly the planned expression. The audit does not replay
every intermediate step or constitute a fresh external reference.

A second run reproduced all eight reports exactly after excluding timings,
peak RSS and compressed-file hashes; all 48 decompressed arrays matched byte
for byte. The local repeat comparison is
`../validation/pressure-link-wall-ablation-repeat-comparison.json`.

The halfway operation changes the effective wall position as well as the
interpolation rule. Its poorer results show sensitivity to that combined
change on these reused synthetic cases; they do not isolate a physical cause,
prove that the interpolated method is correct, or justify promotion. Neither
arm passes the full fixed stage. No GPU, anatomical, patient-specific or
clinical validation follows.

Local artifacts are `../validation/pressure-link-wall-ablation-v1/` and
`../validation/pressure-link-wall-ablation-audit-v2.json`, relative to the
source snapshot root. They include the source variants, logs, reports,
compressed states and run record. To reproduce into new paths:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 scripts/run_pressure_link_wall_ablation.py \
  --fixtures ../validation/pressure-fixtures-current \
  --localization-audit ../validation/pressure-link-transverse-localization-audit-v2.json \
  --output ../validation/new-wall-ablation
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 scripts/audit_pressure_link_wall_ablation.py \
  ../validation/pressure-fixtures-current ../validation/new-wall-ablation \
  ../validation/new-wall-ablation-audit.json
```

The output directory and audit file must not already exist. The original
research inputs remain external to this snapshot and the release archives have
not been restored.
