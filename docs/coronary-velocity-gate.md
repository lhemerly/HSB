# Training gates pass; coronary transfer validation fails

The fixed 5,000-call optimizer resume passes every training accuracy and
numerical gate. Worst regional training velocity error falls from **20.107%
to 19.502%**. The frozen endpoint nevertheless fails the existing validation
geometry: **94.957% global velocity error and 155.405% regional velocity error**.
Pressure-difference errors also exceed their limits. The model remains rejected.

Independent audits confirm these results, including all baseline comparisons
and global/regional gates. Reserved evaluation case 0143 remains unacquired and
unopened. No native solver or API integration is promoted from this fit.

## Frozen experiment

The existing [resume interface](coronary-velocity-resume.md) starts from model
`0b15c340974c77830695a2ec44717440effb9719ada7e1488614bad5d697af02`
and its complete optimizer state at cumulative iteration 10,000. Architecture,
training cases, normalization, objective, pressure response and acceptance
criteria are unchanged. The budget is exactly 5,000 additional calls, with
reports every 500 calls and selection of the fixed final endpoint only.

The first reported checkpoint, local step 500, passes all training gates, but
no checkpoint is selected early. The final run reaches cumulative iteration 15,000 after 10,636 new
closure evaluations, or 31,532 cumulative evaluations. Only after the final
training and numerical gates pass does the trainer evaluate the frozen model
on development validation case 0141. Earlier experiments already used this
validation geometry; it is not a new independent patient test.

The final model SHA-256 is
`492c7a32d2821f70e49fc60be13cbbe11c7c74f230dbc93b12892acaa40f3610`.

## Training results

| Measurement | Parent endpoint | Final endpoint |
| --- | ---: | ---: |
| Constraint objective | 0.000617110 | 0.000129379 |
| Ordinary four-field objective | 0.0250294 | 0.0136493 |
| 0136 global velocity relative L2 | 19.502% | 14.906% |
| 0140 global velocity relative L2 | 19.502% | 14.277% |
| 0139 global velocity relative L2 | 17.358% | 10.355% |
| Worst regional velocity relative L2 | 20.107% | 19.502% |
| Maximum pressure-difference relative L2 | 4.391% | 4.391% |
| Failing velocity regions | 1 | 0 |
| Complete training gate | Fail | Pass |

Every training pressure field is bit-for-bit unchanged. All final serialized
fields replay exactly; the maximum final float64 contraction discrepancy is
`1.77e-6` in normalized units, within the unchanged numerical tolerance.
This establishes fitting feasibility on the three sampled training geometries,
not full-volume or transferable physiological accuracy.

## Validation results

| Relative L2 measurement on 0141 | Model | Best supplied baseline | Required |
| --- | ---: | ---: | ---: |
| Global velocity | 94.957% | 71.512% | <20% |
| rca0 velocity | 155.405% | 100.000% | <20% |
| Global pressure difference | 64.933% | 71.983% | <30% |
| rca0 pressure difference | 78.729% | 106.769% | <30% |

The model beats all supplied baselines on pressure RMSE, but fails the absolute
pressure limits and both global/regional velocity comparisons. Every combined
validation gate is false. The five baselines are boundary-pressure/zero-velocity,
inlet bulk velocity, mean training transfer, closest-geometry transfer and
mesh-distance direction bulk velocity.

Further optimization of the same training fit is not evidence of transfer.
The next model work must address anatomy transfer and data coverage while
preserving reserved evaluation. Case-file unit/time provenance, native
full-volume preparation, intervention generalization, conservative stateful
3D coupling and patient accuracy remain unresolved.

## Independent validation auditor

`scripts/validate_coronary_velocity_holdout.py --root FIT --output NEW_DIRECTORY`
checks eligibility before preparing any validation data. A failed training or
numerical gate must have no validation artifacts and no validation-load marker.
The new auditor is frozen before fitting in the collector's source snapshot.

For an eligible endpoint, the auditor independently reconstructs 19 geometry
stages, checks the spatial context and exported kernels, and explicitly
contracts all 18 validation frames in float64. It exactly replays saved model
and baseline arrays, independently recomputes all **12 metric records**
(model plus five baselines, globally and regionally), verifies region-selection
hashes, and recomputes all baseline, threshold and combined acceptance decisions.
The maximum normalized validation contraction discrepancy is `2.97e-6`.

The [check record](evidence/coronary-velocity-gate-checks.json) pins **359 sources**,
with all preceding 358 unchanged. Five commands pass: syntax, closed-gate
preflight, full fitting, trajectory/state audit and held-out metric audit.
The [trajectory audit](evidence/coronary-velocity-gate-audit.json) covers all
**33 reported training case trajectories / 594 frames** and all ten complete
optimizer checkpoints. A real 500-call replay from the parent's iteration-10,000
checkpoint reproduces the archived local step-500 model and full optimizer
state exactly. It also reruns the existing analytic, checkpoint and resume
guard checks. The independent [validation audit](evidence/coronary-velocity-holdout-audit.json)
confirms model rejection; passing the audit does not mean passing accuracy.

The fit takes 619.48 seconds including startup, the trajectory/state audit
82.50 seconds, and the held-out audit 6.61 seconds. These are the pinned
four-thread CPU environment's observations. No new Rust, GPU or full-workspace
test run is claimed. All models, predictions, contexts, optimizer states,
source snapshots and logs are preserved in the private
[training-gate release](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-gate-2026-10-26).

## Public-asset preparation

The publisher's [0066 specification](https://www.vascularmodel.com/vmr-pdfs/0066_H_CORO_H.pdf)
and [0140 specification](https://www.vascularmodel.com/vmr-pdfs/0140_H_CORO_KD.pdf)
are archived with retrieval hashes and the copyright notice. They do not
certify the numerical-result units or restart timestamps. Their acquisition
does not change the recorded physical-provenance status.

A bounded HTTP-range inspection reads only ZIP directory metadata for the
healthy 0066 project and volume-result archives. It fetches 17,043 bytes total,
without decompressing any member or inspecting any simulation field. The
4,775,031,976-byte result archive contains one 6,328,999,990-byte member. The
316,457,300-byte project archive contains 146 members totaling 457,557,267 bytes.
This establishes preparation resource requirements, not data admission or
whole-archive integrity. Receipts, byte-range hashes, member inventory and the
inspection script are retained under
`data/coronary-velocity-gate-validation/research/` in the same private release.
