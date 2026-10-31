# Transverse-flow localization in the link-closure development cases

The fixed [diagnostic](pressure-link-transverse-localization-plan.md) partitions
the same middle-half channel region used by the existing transverse-flow gate.
It reads regenerated CPU fixtures and link-closure terminal populations; it does
not change the pressure or wall boundary method. The four regenerated fixtures'
11 binary outputs each match the historical hashes. Their reports match the
archived reports except for wall-clock timings. The forward link-closure runs
reproduce the four previously published reference-error sets exactly.

| Case | Transverse fraction | Energy in the two outer radial quarters | Energy in the four axial quarters |
| --- | ---: | ---: | --- |
| N=8, 1x | 1.03993% | 80.95% | 26.49%, 24.57%, 24.00%, 24.94% |
| N=16, 1x | 0.47640% | 98.94% | 23.89%, 24.47%, 24.43%, 27.20% |
| N=16, 2x | 0.49007% | 98.25% | 24.05%, 24.74%, 24.37%, 26.84% |
| N=16, 4x | 0.50028% | 97.85% | 24.12%, 24.83%, 24.36%, 26.69% |

These are shares of **squared** transverse velocity, including the spanwise
component, not shares of the normalized error itself. The quarters divide the
physical width equally; sample counts need not be equal. The axial quarters
divide the measured middle half, not the full channel. In these cases the
transverse energy is concentrated toward the walls and distributed throughout
the sampled axial region. This does not determine whether wall interpolation,
cap closure, grid orientation, transient effects, or their interaction causes
the error. It does not justify tuning on these reused development cases.

The standalone scalar auditor independently reconstructs the population
moments, geometry, Fourier reference and partition sums. It checks all four
cases against the diagnostic and verifies the diagnostic's input hashes. Two
unit tests cover bin boundaries, empty and zero-energy bins, and invalid inputs.
The audit is not a fresh simulation, independent experimental reference, GPU
validation, or clinical validation. The N=8 case remains above the unchanged 1%
transverse gate, and the link closure remains research-only.

Local outputs are `../validation/pressure-link-transverse-localization-v2.json`
and `../validation/pressure-link-transverse-localization-audit-v2.json` relative
to this source snapshot's root. They are external to the source tree; the
historical raw validation release is still absent. Reproduce with the verified
regenerated fixture and replay directories:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 scripts/pressure_link_transverse_localization.py \
  ../validation/pressure-fixtures-current ../validation/pressure-link-replay-current \
  ../validation/new-localization.json
python3 scripts/audit_pressure_link_transverse_localization.py \
  ../validation/new-localization.json ../validation/pressure-fixtures-current \
  ../validation/pressure-link-replay-current ../validation/new-localization-audit.json
OPENBLAS_NUM_THREADS=1 python3 scripts/test_pressure_link_transverse_localization.py
```

Both commands create new output files and reject existing paths. The diagnostic
records input hashes; the scalar audit checks them before reconstructing values.
