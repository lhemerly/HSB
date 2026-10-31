# Isolating the svOneDSolver advective-profile correction

The [Olufsen intervention](svoned-bifurcation-olufsen-plan.md#observed-results) reduced the aortic-bifurcation final-cycle pressure discrepancy to about 188 Pa, with a remaining offset across all three tested grids. Upstream's configured velocity-profile exponent `9` gives `delta=1/(1+9)=0.1`, and its finite-element segment and RCR boundary equations use advective multiplier `1+delta=1.1`; Heart uses `1.0`. Upstream also uses axial viscosity and stabilization absent from Heart. A change to the advective coefficient in Heart would require consistent characteristic speeds, boundary invariants, junctions and energy handling; this experiment measures the potential effect first.

Before observing results, build an isolated copy of the pinned svOneDSolver source and first run its **unmodified** executable on the exact prior input. Require the same 13 upstream assertions, full positive/finite fields and numerical reproduction of the prior native pressure/flow/area outputs within `0.01 dyn/cm²`, `1e-6 cm³/s` and `1e-8 cm²` respectively. Preserve the source archive, pinned input, build commands, output logs, software/toolchain identities, and binary hashes. No changes to the original source/build are permitted.

Then make one explicit local experimental change: in `cvOneDMaterialOlufsen::GetProperty`, return `0.0` for the `delta` property instead of its stored value. This sets the retrieved advective correction to 1.0 in both segment and outlet assembly while leaving the profile exponent and `N=-2*pi*nu*(9+2)` friction coefficient intact. The changed `delta` also enters stabilization and its Jacobian; this is not an isolated pure physical-flux perturbation. Preserve the exact one-line patch and verify the only source-file difference, original and modified SHA-256 hashes and rebuilt binary identity. This is a modified upstream solver, not an upstream-validated case or an integrated production backend.

Run both unmodified and modified executables on the same unmodified two-cycle, 10-element-per-segment input. Separately create one mechanically derived refinement input with 20 elements per segment, `dt=0.0005435 s`, 4000 steps and output every 20 steps; preserve all other cards, waveform bytes and model parameters. Run both executables on that input too, with a 240-second limit per run and retain all failures. The original 10-element unmodified case must still pass all 13 upstream reference assertions; the 20-element or modified cases are not expected to reproduce those fixed assertions. For all four runs require 21/11 node counts as applicable, 201 finite positive-area samples, successful log completion, no convergence warnings, prescribed positive-time inlet flow within `1e-4 cm³/s`, junction flow conservation within `1e-4 cm³/s`, daughter symmetry within `1e-3 dyn/cm²` and `1e-5 cm³/s`, and matching output times. Check the modified run retains the exact input/material cards and unchanged friction setup.

At all final-cycle saved times compare matched coarse nodes against fine even-numbered nodes. Before viewing results, require each solver's 10→20 pressure and flow differences below `75 Pa` and `1e-6 m³/s`. Also compare the modified-minus-unmodified pressure effect at matching coarse and fine nodes and require its max absolute difference below `25 Pa`; report all sample and endpoint values, and keep failed controls. Compare Heart's retained 80-cell Olufsen output to both native variants on the original grid with the established nodal interpolation and fixed scales; record all-time and last-cycle maxima. The informed hypothesis is that the modified 10-element solver's final-cycle maximum pressure difference from Heart will fall below `120 Pa` compared with the original `188.066 Pa`; do not change this target after viewing results. Report the paired native effect, including flow, even if this hypothesis fails.

This is an intervention on an informed idealized case, not a published reference, a clean isolation of all physical/numerical effects, or proof that Heart should adopt an advective coefficient. Local source patches may alter stabilization and boundary behavior; the refinement control jointly changes space and time. The experiment does not establish patient-specific or clinical accuracy.

## Prospective separation of upstream space and time errors

The first intervention did **not** meet the `<120 Pa` Heart/native pressure hypothesis: the modified and unmodified 10-element comparisons were approximately 188.136 and 188.066 Pa, respectively. Both 10→20 native pressure changes were about 95 Pa, failing the predeclared 75 Pa control; the modified-versus-unmodified effect itself changed by only 0.065 Pa under the joint refinement. Preserve all those outcomes. Because the initial refinement changed space and time together, before further results generate three new inputs from the original upstream input with all other cards unchanged: 20 elements with `dt=0.00027175`, 8000 steps and output every 40 steps; 40 elements with `dt=0.0005435`, 4000 steps and output every 20; and 40 elements with `dt=0.00027175`, 8000 steps and output every 40. Use the verified unmodified rebuilt solver only, with the same 240-second limit. Retain the existing unmodified 20-element, `dt=0.0005435` run, yielding a 2×2 space/time matrix on matching saved times.

Apply the same finite, positive, completed-log, waveform, junction and symmetry checks to every run. For the final cycle, separately compare 20→40 coincident-node profiles at each fixed time step and the two time steps at each fixed mesh. Before viewing those results require each maximum pressure difference below `50 Pa` and flow difference below `1e-6 m³/s`. Compare the retained 80-cell Heart solution to all native nodes on the 40-element/fine-time solution and to the matching 20 and 10 native nodes; require the 40-element/fine-time maximum final-cycle pressure difference below `120 Pa` and flow below `1.8e-5 m³/s`. Report whether the original 188 Pa discrepancy shrinks and which isolated refinement changes it most, but retain the failed 10→20 controls and the failed `delta=0` hypothesis. These informed follow-ups cannot establish asymptotic convergence, causality beyond the controlled solver inputs, or medical accuracy.

## Non-stabilized, tight-tolerance controls

All three unmodified stabilized separation runs terminated with a negative area: 20/fine at 0.00135875 s, 40/standard at 1.38158 s and 40/fine at 1.71746 s. The planned 2×2 comparison is therefore unavailable; retain those failures and do not derive metrics from partial output. Before collecting another result, apply the earlier [small-step diagnostic](svoned-small-step-diagnostic-plan.md) configuration to this bifurcation: set only the upstream `useStab` flag to 0 and its nonlinear tolerance to `1e-10`, leaving the physical case, original source, 9-profile exponent and the four space/time combinations unchanged. Use the verified unmodified rebuilt solver and run 20/standard, 20/fine, 40/standard and 40/fine in fresh directories, with a 240-second timeout per run. This changes the numerical formulation and is an informed control, not a reversal of stabilized failures.

Require each run to complete all steps and 201 saved times with finite positive area, no convergence/error warnings, correct waveform and junction/symmetry checks from the previous protocol. Independently estimate total vessel-volume change by trapezoidal integration of the native nodal areas and endpoint flows. Require each saved-window balance residual below `0.05 cm³` and cumulative absolute net residual below `0.1 cm³`; these are endpoint quadrature estimates, not internal-stage conservation. Only if all four native controls qualify, evaluate final-cycle pressure and flow differences at each fixed mesh and fixed time step using the preceding `50 Pa` and `1e-6 m³/s` bounds, and compare retained Heart/40-fine native profiles with the preceding `120 Pa` and `1.8e-5 m³/s` bounds. Preserve all failed stabilized and delta-zero gates. If any required control fails or times out, withhold the 2×2 and Heart accuracy verdicts and report the specific outcome.

## Further non-stabilized time refinement

The four non-stabilized `1e-10` controls completed and passed the prescribed consistency and approximate balance checks. On the 2×2 matrix, the maximum final-cycle fixed-mesh pressure time differences were 44.276 Pa at 20 elements and 44.271 Pa at 40, whereas the fixed-step 20→40 pressure differences were 0.069 and 0.124 Pa. The 40/fine comparison with Heart's 80-cell Olufsen trajectory was 44.571 Pa and 0.0855 mL/s. These controls passed their declared bounds; the original stabilized and delta-zero failures remain failed. This is an informed setting change, not proof that all native cases are stable.

Before collecting new data, run the same unmodified native solver and non-stabilized `1e-10` configuration at 40 elements with (a) `dt=0.000135875 s`, 16000 steps, saving every 80; and (b) `dt=0.0000679375 s`, 32000 steps, saving every 160. Use the same physical cards, waveform, two cycles and 240-second per-run limit. Apply the exact previous qualification, waveform, symmetry, junction and approximate vessel-volume balance bounds. Only if both qualify, compare retained 40/fine→40/ultrafine and ultrafine→deep final-cycle profiles, requiring pressure maxima below 25 Pa and 12.5 Pa and flow maxima below `5e-7` and `2.5e-7 m³/s`, respectively. Compare Heart's retained 80-cell trajectory to the 40/deep native profiles at all 41 matching nodes, requiring final-cycle maximum pressure difference below 20 Pa and flow below `1.8e-5 m³/s`. Record all failures, keep earlier verdicts and do not interpret these informed refinements as independent patient or clinical validation.

## Heart-side sensitivity against the deeper native control

The non-stabilized 40-element ultrafine and deep native runs qualified. Their final-cycle pressure changes were 22.156 Pa (fine→ultrafine) and 11.083 Pa (ultrafine→deep), and the Heart-80/native-deep maximum was 15.020 Pa and 0.0398 mL/s, passing the prespecified bounds. The remaining comparison difference is close to the observed native time-step sensitivity. Prior stabilized failures and the delta-zero hypothesis failure remain failed.

Before viewing additional results, extend only the bifurcation example's permitted cell counts to 160, run the identical Olufsen/WENO/extrapolated-flow case at 160 cells per segment and CFL `0.125`, and replay the prior 80-cell output byte-for-byte. Reuse the retained 40/80 CFL `0.125` and 80 CFL `0.25` trajectories and the qualified 40-element/deep native solution. Check finite positive states, rest, inlet waveform, junction continuity, daughter symmetry and volume balance using the earlier bounds. Over the final cycle require Heart 40→80 and 80→160 pair-averaged cell pressure/flow differences below `10 Pa`/`5e-7 m³/s` and `5 Pa`/`1e-7 m³/s`, respectively; require the fixed-80 CFL change below `2 Pa`/`1e-7 m³/s`. Compare Heart 160 to all 41 native deep nodes at the saved times, requiring maximum pressure/flow differences below `20 Pa`/`1.8e-5 m³/s`. If required native or Heart prechecks fail, withhold these comparisons. Preserve the deep native 11.083 Pa time sensitivity and all earlier failed gates; these informed controls do not establish patient or clinical accuracy.

## Native time-log audit hardening

Before finalizing the record, strengthen the native-output precheck: in addition to step count and final time, require every logged time to be strictly increasing and within `5.1e-6` relative of its expected step time, allowing for the solver's six-significant-digit log formatting. Retain the original reports and audit source, rerun the original delta-zero, non-stabilized matrix and deep audits with the same data, and require their numerical reports and verdicts to be byte-identical. Test rejection of a duplicated logged time. This checks log consistency and does not prove continuous-time accuracy.

## Complete paired-effect reporting

The initial intervention audit recorded the location where the 10- and 20-element delta-zero effects differed most, but did not separately record each grid's largest absolute delta-zero effect. Before reviewing those maxima, extend the audit to report the signed peak modified-minus-unmodified pressure and flow effect on each native grid over the final cycle, including segment, node and time. Preserve the earlier audit, its failed hypothesis and control gates, and verify the new report's existing fields are unchanged. This is descriptive reporting of the same informed intervention, not a new acceptance threshold.

## Observed results

The isolated unmodified rebuild reproduced the prior native pressure, flow and area files exactly and passed all 13 upstream assertions. The delta-zero patch changed only the intended source line. On the 10-element grid, the Heart/native final-cycle pressure maximum changed from **188.066 to 188.136 Pa**, so the `<120 Pa` hypothesis failed. Across the final cycle, the largest modified-minus-unmodified pressure effect was **7.216 Pa** on the 10-element grid and **7.263 Pa** on the 20-element grid; the effect also includes the changed stabilization and boundary terms. Both 10→20 native pressure changes were approximately **95.2 Pa**, exceeding the declared 75 Pa control, while their paired effect differed by at most 0.065 Pa. This does not support making the advective correction the next production change on this evidence.

The stabilized 20/fine, 40/standard and 40/fine attempts all exited with a negative-area error, at 0.00136, 1.38158 and 1.71746 s respectively. Their planned 2×2 comparison was withheld. With stabilization off and Newton tolerance `1e-10`, all four separately generated controls completed and passed the waveform, finite-area, junction, symmetry and endpoint-quadrature balance checks. Fixed-mesh time refinement changed final-cycle pressure by up to 44.28 Pa; fixed-time 20→40 spatial changes were at most 0.124 Pa. The deeper time refinements changed pressure by 22.16 and 11.08 Pa. These are sampled differences in one numerical configuration, not a general native-solver stability or error guarantee.

On that qualified deep native control, Heart 160 versus native 40 differed by at most **14.99 Pa** and **0.0403 mL/s** over the sampled final cycle. Heart's final-cycle 40→80 and 80→160 pressure differences were 3.39 and 1.72 Pa, and its fixed-80 CFL difference was 0.025 Pa. The native last time-step difference of 11.08 Pa remains material relative to the 14.99 Pa cross-solver difference. All new non-stabilized and Heart-side declared checks passed; the overall record remains **failed** because the original stabilized refinement controls and delta-zero hypothesis failed. No clinical or patient accuracy follows.

Two initial isolated build configurations failed while attempting to fetch the optional unit-test framework; the successful third used `ENABLE_UNIT_TEST=OFF` and the already available JSON dependency. The time-log guard was added after the initial reports; repeating all three earlier audits produced byte-identical reports, and an intentionally duplicated log time was rejected. Eight intervention-audit and six Heart-side integrity tests passed. The [evidence record](evidence/svoned-bifurcation-advection.json) preserves all outcomes and hashes, including failures. Solver package tests, lint, Rust 1.88, formatting and the default workspace all-target check passed. The separately targeted cubic-pressure coupling test later passed with its required trace path, and its trace audit passed; it used the earlier solver build before the Olufsen changes. The previously interrupted broad coupling suite was not rerun to completion.

The prior comparison plans were updated afterward to reflect the finished targeted test. Their earlier evidence records hash the versions at their respective commits; their predeclared protocol prefixes remain unchanged.

## Reproduction

Use absolute paths for an empty `OUT`, pinned upstream source `SRC`, local nlohmann-json v3.12.0 source `JSONSRC`, the previous qualified native output `PRIOR_NATIVE`, and retained prior Heart outputs `HEART40`, `HEART80`, `HEART80_COARSE`; their expected hashes are in the prior evidence. Build isolated binaries and generate all inputs from the pinned original. The helper below saves every actual exit code; failures are evidence and must not be silently replaced.

```sh
INPUT="$SRC/Tests/SystemTests/cases/bifurcation_RCR.in"
cp -a "$SRC" "$OUT/source"
cmake -S "$OUT/source" -B "$OUT/build" -DCMAKE_BUILD_TYPE=Release -DENABLE_UNIT_TEST=OFF -DBUILD_TESTING=OFF -DFETCHCONTENT_SOURCE_DIR_NLOHMANN_JSON="$JSONSRC"
cmake --build "$OUT/build" -j2
cp "$OUT/build/bin/OneDSolver" "$OUT/unmodified"
python3 scripts/derive_svoned_bifurcation_refinement.py "$INPUT" "$OUT/refined.in"
run_case() { mkdir "$1"; (cd "$1" && timeout 240 "$2" "$3" > oned.log 2>&1); rc=$?; printf '%s\n' "$rc" > "$1/exit"; }
run_case "$OUT/u10" "$OUT/unmodified" "$INPUT"
run_case "$OUT/u20" "$OUT/unmodified" "$OUT/refined.in"
patch -p1 -d "$OUT/source" < patches/svoned-olufsen-delta-zero.patch
cmake --build "$OUT/build" -j2
cp "$OUT/build/bin/OneDSolver" "$OUT/modified"
run_case "$OUT/m10" "$OUT/modified" "$INPUT"
run_case "$OUT/m20" "$OUT/modified" "$OUT/refined.in"
python3 scripts/audit_svoned_bifurcation_advection.py "$INPUT" "$OUT/refined.in" "$SRC" "$OUT/source" "$PRIOR_NATIVE" "$OUT/u10" "$OUT/u20" "$OUT/m10" "$OUT/m20" "$HEART80" "$OUT/advection-audit.json"
for mode in 20fine 40standard 40fine; do
  python3 scripts/derive_svoned_bifurcation_separation.py "$INPUT" "$mode" "$OUT/stab-$mode.in"
  run_case "$OUT/stab-$mode" "$OUT/unmodified" "$OUT/stab-$mode.in"
done
for mode in 20standard 20fine 40standard 40fine; do
  python3 scripts/derive_svoned_bifurcation_nostab.py "$INPUT" "$mode" "$OUT/nostab-$mode.in"
  run_case "$OUT/nostab-$mode" "$OUT/unmodified" "$OUT/nostab-$mode.in"
done
for mode in ultra deep; do
  python3 scripts/derive_svoned_bifurcation_nostab_deeper.py "$INPUT" "$mode" "$OUT/nostab-$mode.in"
  run_case "$OUT/nostab-$mode" "$OUT/unmodified" "$OUT/nostab-$mode.in"
done
```

Create the two audit manifests from those paths and recorded exit codes, then run the audits. The observed overall verdicts intentionally return nonzero because prior failures are retained; run the commands independently of any shell `set -e` policy.

```sh
export OUT INPUT HEART80
python3 - <<'PY'
import json, os
from pathlib import Path
o=Path(os.environ['OUT']); modes=('20standard','20fine','40standard','40fine')
status={x:int((o/f'nostab-{x}'/'exit').read_text()) for x in modes}
(o/'nostab-exits.json').write_text(json.dumps(status))
m={'input':os.environ['INPUT'],'heart':os.environ['HEART80'],'prior':str(o/'advection-audit.json'),'exits':str(o/'nostab-exits.json'),
 'runs':{x:{'input':str(o/f'nostab-{x}.in'),'directory':str(o/f'nostab-{x}')} for x in modes},
 'stabilized_failures':{x:{'input':str(o/f'stab-{x}.in'),'directory':str(o/f'stab-{x}'),'exit_code':int((o/f'stab-{x}'/'exit').read_text())} for x in ('20fine','40standard','40fine')}}
(o/'nostab-manifest.json').write_text(json.dumps(m))
PY
python3 scripts/audit_svoned_bifurcation_nostab.py "$OUT/nostab-manifest.json" "$OUT/nostab-audit.json"
python3 - <<'PY'
import json, os
from pathlib import Path
o=Path(os.environ['OUT']); names=('ultra','deep')
(o/'deep-exits.json').write_text(json.dumps({x:int((o/f'nostab-{x}'/'exit').read_text()) for x in names}))
m={'input':os.environ['INPUT'],'heart':os.environ['HEART80'],'prior':str(o/'nostab-audit.json'),'exits':str(o/'deep-exits.json'),'baseline':str(o/'nostab-40fine'),
 'runs':{x:{'input':str(o/f'nostab-{x}.in'),'directory':str(o/f'nostab-{x}')} for x in names}}
(o/'deep-manifest.json').write_text(json.dumps(m))
PY
python3 scripts/audit_svoned_bifurcation_nostab_deeper.py "$OUT/deep-manifest.json" "$OUT/deep-audit.json"
cargo run --release -p hemo-solver-1d --example svoned_bifurcation_rcr --locked -- "$INPUT" 160 0.125 olufsen > "$OUT/heart160.json"
python3 scripts/audit_svoned_bifurcation_heart160.py "$INPUT" "$OUT/nostab-deep" "$OUT/deep-audit.json" "$HEART40" "$HEART80" "$OUT/heart160.json" "$HEART80_COARSE" "$OUT/heart160-audit.json"
```

The `INPUT` and `OUT` variables must be absolute because runs execute in their own directories. The Heart example uses the original input's waveform; the audits require exact pinned input and retained-output hashes. Exit status files and digests are local provenance aids, not authenticated records. No result here supports clinical use.
