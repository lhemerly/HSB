# Supply a 1D RCR outlet

`hemo-sim prepare-1d-outlet` creates a case with explicitly supplied parameters for one selected svOneDSolver RCR outlet: proximal resistance `Rp`, compliance `C`, distal resistance `Rd` and distal pressure `Pd`. These values are modeling inputs; the command does not estimate them from imaging or blood-pressure measurements, establish physiological plausibility, or provide clinical predictions.

## Prepare a case

The config follows [the synthetic example](../examples/svoned/synthetic-outlet-config.json). The conversions are caller assertions:

```text
Rp_case = Rp_input × resistance_case_units_per_input_unit
Rd_case = Rd_input × resistance_case_units_per_input_unit
C_case  = C_input  × compliance_case_units_per_input_unit
Pd_case = Pd_input × pressure_case_units_per_input_unit + pressure_offset_case_units
```

`Rp`, `C`, `Rd` and all three scale factors must be finite and positive; pressure and its offset must be finite. The pressure reference must be stated explicitly. The tool checks for overflow in the pinned solver's RCR coefficient, but does not verify the numerical units or that the parameters are appropriate for the case. It cannot establish whether pressure is absolute or relative to the chosen reference. The caller must confirm units, sign, source, geometry, time-varying input, parameter uncertainty and initial state independently.

The source case must contain the named segment as an existing `RCR` outlet with a three- or four-value inline `LIST` table. The pinned solver interprets the values as `Rp, C, Rd` and an optional `Pd`; when `Pd` is omitted it defaults to zero. A target whose outlet node is another segment's inlet is rejected, but topology and physical outlet placement are not otherwise validated. The generated case assigns **a new table to only the selected segment**, even when the original table is shared by several outlets. It leaves the old table and the other segments unchanged, strips original comments that could describe stale parameters, and preserves the original source separately. To change another outlet, repeat the command using the newly generated case and a new output directory.

The output directory contains `source.in`, `config.json`, `case.in` and `outlet-preparation.json`. The report records original and new values, whether the original distal pressure was implicit, conversion factors, unit and provenance assertions, and hashes. Hashes identify bytes but do not authenticate the inputs. Configurations and cases can contain sensitive information; Unix output directories and files are owner-only, but no de-identification is performed. This preview is not an approved identifiable-patient-data workflow.

## Synthetic example

The upstream bifurcation has two branches sharing an RCR table. The synthetic config leaves `seg2` alone and increases `seg1`'s distal resistance by 50%. All values are illustrative and are not patient measurements. Choose new private output paths:

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim run-1d --solver /path/to/OneDSolver \
  --case examples/svoned/bifurcation_RCR.in --output /private/path/baseline \
  --units unverified --provenance 'synthetic upstream bifurcation'
./target/release/hemo-sim prepare-1d-outlet \
  --case examples/svoned/bifurcation_RCR.in \
  --config examples/svoned/synthetic-outlet-config.json --output /private/path/outlet-case
./target/release/hemo-sim run-1d --solver /path/to/OneDSolver \
  --case /private/path/outlet-case/case.in --output /private/path/modified \
  --units unverified --provenance 'synthetic single-outlet perturbation'
python3 scripts/audit_svoned_outlet_demo.py examples/svoned/bifurcation_RCR.in \
  /private/path/outlet-case /private/path/baseline /private/path/modified
```

In the locally checked run, both cases completed 2,000 steps without logged errors or warnings. The baseline passed the 13 upstream bifurcation assertions. The audit verified that only the selected segment's table reference changed, independently checked all native field hashes and both cases' inlet waveform and junction flow, and compared final-cycle outlet flows. The mean of the 100 saved final-cycle `seg1` outlet values changed from `3.839` to `2.972 cm³/s`; `seg2` changed from `3.839` to `4.366 cm³/s`. These are observations for one synthetic numerical perturbation, not a sensitivity estimate or physiological validation. See the [evidence record](evidence/svoned-outlet.json).

The solver's temporal interpolation, output cadence, boundary formulation, parameter conversion and case-specific convergence still require independent review. Patient-specific model calibration, uncertainty propagation, independent measurements and validation for each medical application remain open.
