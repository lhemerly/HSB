# svOneDSolver tube-RCR steady comparison protocol

Compare the upstream SimVascular svOneDSolver system-test case `tube_rcr.in`, at source commit `8939eed9f21820f3caa551fa22a9eb8b4972a1a8`, with Heart's 1D vessel and RCR terminal. Run the unmodified upstream input and retain its actual output. Its documented reference is a quasi-rigid uniform tube with a constant inlet and an RCR outlet, in cgs units. This is an upstream documented synthetic test, not a patient or clinical benchmark. It is not the same as the earlier pulse fixture.

Convert cgs to SI: length 10 cm = 0.1 m, reference area 1 cm² = 1e-4 m², flow 100 cm³/s = 1e-4 m³/s, density 1.06 g/cm³ = 1060 kg/m³, viscosity 0.04 g/(cm s) = 0.004 Pa s, resistance 50 dyn s/cm⁵ = 5e6 Pa s/m³ for each RCR resistor, and compliance 0.001 cm⁵/dyn = 1e-8 m³/Pa. Reference pressure and distal pressure are zero. The external Olufsen wall has reference stiffness `(4/3)*1e9 dyn/cm²`, or `1.333333333e8 Pa`, when its exponential term is negligible. Heart's wall law is different away from the reference area; also the upstream parabolic-flow momentum correction differs from Heart's, so this comparison is limited to the quasi-rigid near-steady regime. Both use Poiseuille drag for the configured profile.

In Heart use 50 cells. Initialize each cell at the analytic rigid-tube steady flow and at its cell-center pressure `p(x)=Q*(Rout+8*pi*mu*(L-x)/A²)`, with area from Heart's own wall law. Set the RCR capacitor to `Q*Rd`, run 0.005 s with a prescribed constant inlet, and retain every final cell and capacitor state. This intentionally does not match the upstream zero-flow startup, and cannot validate transient wave propagation. Enforce normal network bounds and check the terminal total pressure using the capacitor and local characteristic outlet flow. Record solver or stability failures rather than changing this protocol.

For svOneDSolver, require upstream's declared endpoint pressure and flow tolerances against its analytic reference; confirm the output files have 51 nodes and finite values. Convert its final nodal pressures and flows to SI. For each of Heart's 50 cell centers compare to the linear interpolation of its two adjacent external nodes and to the rigid-tube analytic pressure and flow. Require maximum normalized pressure and flow errors below `0.01`, using respectively `1100.5309649 Pa` and `1e-4 m³/s` as fixed scales, for both Heart-versus-external and Heart-versus-analytic. Also require capacitor pressure within `0.01` of the `500 Pa` scale and network absolute volume residual below `1e-13 m³`. Compare the entire pressure and flow profile, not just endpoints. The analytic model is a quasi-rigid limit, not an exact solution of either deformable system; no convergence order or transient agreement is inferred. Preserve pre-run protocol hash, upstream input and source/build identifiers, logs, and comparison receipt.

## Initial result, correction, and matched-stiffness control

The initial Heart run and upstream run completed, and the Heart-versus-reference profile gates passed. The first audit incorrectly tested the native `100 cm³/s` endpoint after binary conversion to SI, which made that upstream gate fail on rounding; the corrected audit applies the upstream `pytest.approx` check in cgs, including its `1e-8` absolute floor. Both audit reports are retained.

The initial protocol's assertion that the exponential stiffness term is negligible was **wrong**: at the upstream reference radius `sqrt(1/pi) cm`, `1e15*exp(-20*r)` is `1.257510275e10 dyn/cm²`, larger than `K3=1e9 dyn/cm²`. Thus the upstream reference stiffness is `1.810013700e9 Pa`, about 13.58 times the `1.333333333e8 Pa` used in the initial Heart run. Its passing comparison is a useful quasi-rigid-limit check but is not a stiffness-matched comparison. The phrase “total pressure” in the initial protocol should read **static pressure**. Preserve the initial protocol, source, logs, comparison and discrepancy.

Before the follow-up run, keep the same upstream output, Heart geometry, initialization procedure, 50 cells, 0.005 s, RCR, reference scales and all gates. Set Heart stiffness to `(4/3)*(1e15*exp(-20*sqrt(1/pi))+1e9)*0.1 Pa`, calculated using the upstream cgs reference radius and converted to SI. Run the same independent profile and conservation audit. This matches the reference pressure-area derivative at the reference state, not the full nonlinear wall law; it still does not match the upstream momentum correction or zero-flow startup. Record any failures without adjusting thresholds.

## Corrected control result

The corrected-stiffness Heart run completed 4,626 accepted steps and passed all comparison and upstream endpoint gates. The maximum differences over all 50 Heart cell centers were `0.00073099` of the pressure scale and `0.0000007677` of the flow scale against the 51-node svOneDSolver profile. The corresponding differences against the rigid analytic profile were `0.00073092` and `0.0000007677`. The absolute reported combined-network volume residual was `1.74e-20 m³`. These values are not error estimates for a pulsatile or physiological wall model.

The reference is the unmodified [upstream system-test input](https://github.com/SimVascular/svOneDSolver/blob/8939eed9f21820f3caa551fa22a9eb8b4972a1a8/Tests/SystemTests/cases/tube_rcr.in), evaluated by [upstream endpoint checks](https://github.com/SimVascular/svOneDSolver/blob/8939eed9f21820f3caa551fa22a9eb8b4972a1a8/Tests/SystemTests/test_integration.py). The [independent audit](../scripts/audit_svoned_rcr_steady.py) checks those endpoint values and all 50 interpolated profile positions, with the corrected reference stiffness checked explicitly. Upstream's output has two saved solution columns per node; those columns are not time coordinates. Retained paths and hashes, the earlier mis-scaled test and the first audit failure are identified in the [receipt](evidence/svoned-rcr-steady-comparison.json).

To reproduce, build the pinned upstream source with its `nlohmann_json` v3.12.0 dependency and its default skyline solver, then run the original input in an empty output directory. From this checkout, with `ONED` set to the compiled binary and `SRC` to the pinned source directory:

```sh
mkdir -p "$OUT"
(cd "$OUT" && "$ONED" "$SRC/Tests/SystemTests/cases/tube_rcr.in" > oned.log 2>&1)
HEART_SVONED_STIFFNESS=matched cargo test -p hemo-solver-1d --test svoned_rcr_steady --locked -- --nocapture > "$OUT/heart.log" 2>&1
python3 scripts/audit_svoned_rcr_steady.py "$OUT" "$OUT/heart.log" "$OUT/comparison.json" --matched
python3 scripts/test_audit_svoned_rcr_steady.py "$OUT" "$OUT/heart.log"
```

`OUT` must be an empty directory and `ONED`, `SRC`, and `OUT` should be absolute paths. This checks a documented synthetic steady-state case. Matching patient geometry, unsteady waveforms, deformation, startup and other boundary conditions remains necessary for broader solver validation.
