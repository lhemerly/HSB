# Comparison with the CEPS BR77 single-cell reference

## Protocol

The pinned [CEPS 25.07.04 source archive](ceps-stimulus-mapping-plan.md) contains `tests/data/ode/BR77Ref.dat` (SHA-256 `fa51582c9e574d0dc097d9aec1adddd85a0c57c821849011056ff1b5832ecee3`), a 500 ms voltage trajectory sampled every 0.01 ms. The upstream `testBR77` associates it with the Beeler–Reuter initial state, a 0.5 µA/mm² inward pulse from 10 to 11 ms and a nominal 0.01 µF/mm² capacitance. Its referenced Python source uses SciPy VODE/BDF and slightly rounded expressions for three gate-rate exponents. HEART uses the published CellML expressions with denominators 13.89, 6.67 and 17.5, while the CEPS source uses multipliers 0.072, 0.15 and 0.057. This is therefore a close model variant, not an exactly matched equation set. The archived reference is an upstream test artifact; no CEPS tissue executable has been run here, and its precise numerical-generation environment is not independently verified.

Run the HEART single-cell model with its default initial state, the same pulse and Euler steps of 0.001 and 0.0005 ms. Align output at the 50,000 reference times; do not interpolate or tune timing. Compare voltage pointwise over the first 100 ms and over the full 500 ms. As an informed **comparison criterion**, require the discrete first-100-ms relative voltage L2 difference `sqrt(sum((Vheart - Vreference)^2)/sum(Vheart^2))` to be below 0.01 for each step. CEPS's own test uses the same nominal 1% threshold and 100 ms interval, but uses a higher-order time integrator for the norm and a different solver; this discrete criterion is not an exact replay of its test. Report maximum absolute differences and full-duration errors without applying an additional after-the-fact pass threshold. Preserve any failed criterion and make no tissue, patient, or clinical validation claim.

## Observed comparison and equation control

Both original CellML-convention runs passed the prespecified first-100-ms discrete relative L2 bound: `0.00125205` at 0.001 ms and `0.00121591` at 0.0005 ms. Over the full 500 ms the finer run's maximum voltage difference was `0.74665 mV` at 287.05 ms, and its relative L2 difference was `0.0038322`. This long-run difference did not decrease with the smaller Euler step; the first-100-ms criterion does not imply full-trace or tissue agreement.

After seeing this difference, a separate control integrated the CEPS-distributed Python equations using RK4 at 0.005 and 0.0025 ms. Their maximum voltage difference was `0.00000219 mV`. The finer rounded-equation RK4 trajectory differed from the archived CEPS reference by at most `0.00975 mV`. Changing **only the three rounded exponents** in that independently integrated model to the CellML denominators produced a `0.74727 mV` maximum change; the existing HEART 0.0005-ms trajectory then differed from this three-term control by at most `0.06201 mV`. This supports the three gate-rate conventions as the main explanation for the persistent difference in this one trace; integration and reference-generation differences also remain.

HEART now exposes `EquationVariant::CepsRoundedRates` as an explicit opt-in for cell rates/steps and `TissueModel::new_with_variant`. `Cellml` remains the default. The opt-in uses the three CEPS-rounded coefficients but is not a claim that every CEPS tissue setting is matched. As a post-hoc check, the opt-in 0.0005-ms cell run had `0.0001464` first-100-ms relative L2 and `0.07169 mV` maximum full-trace error against the archived reference. It was not part of the prespecified pass condition.

A synthetic refinement-1 slab using the opt-in completed 40,000 steps and recorded `equation_variant: ceps-rounded`; all 117 nodes activated. A default refinement-2 slab reproduced the previously archived trace, activation and stimulus files byte for byte. These are HEART-only software checks; no CEPS tissue simulation or cross-solver tissue comparison has been performed. The [result receipt](evidence/ceps-br77-cell-reference.json) records source, reference, executable and output hashes, numerical checks and limits.

## Reproduce

Obtain and hash-check the pinned CEPS source archive as described in the [stimulus mapping](ceps-stimulus-mapping-plan.md). These commands generate new outputs and require Rust; the optional rounded-equation audit additionally uses Python with NumPy to import the upstream file. `$CEPS_ROOT` is the extracted source root.

```sh
cargo build --release -p hemo-electrophysiology --example br77_ceps_reference --example run_br77_slab --locked
./target/release/examples/br77_ceps_reference /tmp/heart-br77-ceps.csv
python3 scripts/compare_ceps_br77_cell.py "$CEPS_ROOT/tests/data/ode/BR77Ref.dat" /tmp/heart-br77-ceps.csv target/release/examples/br77_ceps_reference /tmp/heart-br77-ceps-result.json
python3 scripts/audit_ceps_br77_rounding.py "$CEPS_ROOT/tests/data/ode/cellMlModels/BR77.py" "$CEPS_ROOT/tests/data/ode/BR77Ref.dat" /tmp/heart-br77-ceps.csv /tmp/heart-br77-rounding.json
./target/release/examples/run_br77_slab 1 /tmp/heart-br77-ceps-slab 1 ceps-rounded
```

The rounded-equation audit checks both upstream hashes before loading that source. The three-exponent control modifies the verified source only in memory. `run_br77_slab` accepts `cellml` or `ceps-rounded` after the time factor, and records the choice in its manifest; omitted variant uses `cellml`. Existing comparison tooling reports a missing variant in historical manifests as `legacy-unrecorded`. A matching tissue run in CEPS, along with independent geometry, stimulus and numerical verification, is still required.
