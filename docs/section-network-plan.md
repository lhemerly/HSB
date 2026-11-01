# Section-preserving 1D network: verification plan

Use the existing synthetic DICOM ellipsoid, three measured midpoint sections and the modified `1e-6` Newton-tolerance tube template. Create three otherwise identical serial networks with 4, 8 and 16 finite elements per section. Each section has constant reference area, a straight synthetic axis and a solver junction to the next. Run the pinned unmodified svOneDSolver executable via `hemo-sim run-1d`, with its bounded log/error checks. The 8-element case was already run when this follow-up plan was written; the 4- and 16-element outcomes had not been inspected.

For all three runs require 1,000 logged steps, completion, no solver warning/error lines, positive finite area and 2 saved columns per node. Independently verify the geometry and case hash chain, the emitted section lengths/areas and endpoints; compare every normalized CSV value with the native output. At each joint and saved state require the absolute flow mismatch below `1e-5 cm³/s` and pressure mismatch below `0.01 dyn/cm²`. In the final state compare coarse nodes against the corresponding fine nodes for 4→8 and 8→16, requiring absolute differences below `0.5 dyn/cm²` for pressure and `1e-5 cm³/s` for flow. The absolute thresholds and synthetic units are for this numerical check only. Compare the final inlet pressure with the sum of the circular Poiseuille section resistances and the unchanged outlet resistance, requiring a difference below `0.1 dyn/cm²`; discontinuous areas and the nonlinear solver make this an approximate steady reference, not an identity.

Report all failed checks, and do not infer time-step convergence, full transient accuracy, patient anatomy or clinical validity from these two saved states. Use separate directories and retain run receipts, input/config snapshots and output hashes. The template's original `1e-8` Newton tolerance logged errors in the earlier single-vessel run; the changed tolerance is not an upstream-system-test reproduction.

## Observed outcome

All three runs completed 1,000 steps without logged errors or warnings; the stated geometry, hash-chain, normalized-data, junction and approximate steady-reference checks passed. The largest final-state pressure difference at coincident nodes was `7.0e-7 dyn/cm²` for 4→8 and `6.0e-7 dyn/cm²` for 8→16; the largest flow differences were `1.1e-10 cm³/s` or less for each comparison. Initial and final junction pressure differences were at most `3.0e-7 dyn/cm²`, and joint flow matched at the output precision. The 8-element inlet pressure was `10008.2030004 dyn/cm²`, versus `10008.2043039 dyn/cm²` for the approximate Poiseuille calculation.

An intentionally modified raw flow value was rejected by the independent audit. The [evidence record](evidence/section-network-demo.json) lists case, solver, CSV and log hashes and the observed metrics. The very small grid differences reflect this short, synthetic, steady-input test with only two saved states; they must not be generalized to transient or patient simulations.

## Reproduce

First create the synthetic `segmented` and `measured` directories shown in [the image workflow](dicom-to-svoned.md#reproduce-the-synthetic-image-workflow). Set `BASE` to a new private directory and `ONED` to the trusted pinned executable. This uses Python only to create two test configs and audit results; the Rust application does not require it at runtime.

```sh
mkdir "$BASE"
export BASE
python3 - <<'PY'
import json, os
from pathlib import Path
base = Path(os.environ['BASE'])
config = json.loads(Path('examples/svoned/synthetic-sections-config.json').read_text())
for n in (4, 8, 16):
    config['elements_per_section'] = n
    (base / f'config-{n}.json').write_text(json.dumps(config, indent=2) + '\n')
PY
for n in 4 8 16; do
  ./target/release/hemo-sim prepare-1d --geometry /private/path/measured/geometry.json \
    --template examples/svoned/tube_rcr_tolerance_1e-6.in \
    --config "$BASE/config-$n.json" --output "$BASE/case-$n"
  ./target/release/hemo-sim run-1d --solver "$ONED" --case "$BASE/case-$n/case.in" \
    --output "$BASE/run-$n" --units unverified --provenance 'synthetic DICOM sections'
done
python3 scripts/audit_section_network_demo.py /private/path/segmented /private/path/measured \
  "$BASE/case-4" "$BASE/run-4" "$BASE/case-8" "$BASE/run-8" "$BASE/case-16" "$BASE/run-16"
```
