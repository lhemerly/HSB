# Investigation of the lower pressure case energy mismatch

The original synthetic lower-case all-frame audit failed its predeclared cumulative-energy comparison. The mechanics runner's logged and independently reconstructed residual differ by about `2.08e-19 J`. Do not change that threshold or erase the result.

Before inspecting higher-precision results, independently reconstruct the final-frame passive energy at 40 and 60 decimal digits from the saved binary64 mesh coordinates and displacement, using a general 3-by-3 inverse and direct compressible neo-Hookean energy formula. Verify the frame and mesh hashes, reject non-positive determinants, and check the implementation against the analytic simple-shear energy. Compare both decimal calculations, the existing NumPy long-double formula, and the solver's final passive energy. The 40- and 60-digit values must agree within `1e-30 J` for the decimal result to be considered numerically resolved. Repeat for all three pressure cases without choosing cases based on the outcome.

This checks the final stored-field energy calculation only: it does not prove conservation, dynamic accuracy, clinical validity, or identify every source of error. Preserve all prior checks and report any failure. No patient data.

## Correction and verification plan

The independent decimal check exposed an inaccurate direct subtraction in the constitutive energy near the existing small-strain branch boundary. Add a regression test using independent 65-digit energies for mixed normal and shear deformations, then algebraically cancel the first-order isochoric terms before floating-point evaluation. Preserve the stress and tangent formulas. Re-run the full mechanics tests and all three original image-pressure inputs with the rebuilt runner. Apply the **unchanged** all-frame independent audit, compare saved displacement and velocity fields with the original runs, and repeat the independent decimal check on all three final frames. Retain the first failure and both sets of outputs. These checks do not establish a general convergence or external-solver benchmark.

## Observed results

The 40- and 60-digit decimal reconstructions agreed within `3e-43 J` for each original final frame. For the lower case, long-double and 60-digit results differed by approximately `1.1e-23 J`, while the original solver's final passive energy was lower by `2.084e-19 J`. A regression using mixed normal and shear strain reproduced the loss of accuracy in the original formula. The corrected formula cancels its linear terms algebraically; the material stress and tangent expressions remain unchanged.

With the corrected runner, all three original cases passed the unchanged all-frame independent audit. For the lower case, the corrected solver's final passive energy differed from the decimal reference by `1.98e-23 J`. All saved nodal displacement and velocity values matched the original runs exactly for all 101 frames in each case. The original lower-case failure remains recorded in [the earlier evidence](evidence/image-pressure-workflow.json); [the correction evidence](evidence/image-pressure-energy-correction.json) includes both sets of hashes and results. The full mechanics and hemo-sim test suites passed. These are synthetic numerical checks, not a spatial convergence study or validation against a mature external mechanics solver.

To reproduce, run the three cases as described in [the image-pressure workflow](image-pressure-workflow-cli.md), then for each new run use:

```sh
python3 scripts/audit_electrical_dynamics_energy.py /private/path/demo-volume/mesh.vtu /private/path/demo-electrical /private/path/demo-lower examples/electrical/synthetic-pressure-measurements.csv
python3 scripts/check_image_pressure_energy_decimal.py /private/path/demo-volume/mesh.vtu /private/path/demo-lower
python3 scripts/compare_image_pressure_fields.py /private/path/old-lower /private/path/demo-lower
```

These independent diagnostics require Python and NumPy with a long-double mantissa of at least 63 bits; the solver itself is Rust. The decimal check uses Python's standard `decimal` module.
