# Check a 0D chamber's sampled volume balance

`hemo-sim cardiac-balance` checks the volume trace in a [cardiac-cycle report](cardiac-cycle.md) against one caller-selected inflow and its selected outflow. For each pair of saved samples it computes:

```text
residual = volume_change − (integrated_inflow − integrated_outflow)
```

The caller supplies `--inflow-sign` and `--outflow-sign`, each `1` or `-1`, to orient the fields so positive inflow enters the chamber and positive outflow leaves it. The caller also supplies a positive `--flow-time-to-volume` factor that converts the numerical product of flow and time into the volume field's units. Both selected flow fields must use the same units. Field selection, signs, conversion factor and unit labels are assertions; the tool cannot verify them.

This check assumes **exactly one selected inflow and one selected outflow** account for the chamber's volume change. It is unsuitable as a complete balance if another inflow, outlet, shunt, source or sink exists. The program verifies that all three fields come from the same recorded run and time window, but cannot establish their anatomical locations or completeness.

The program integrates each signed flow by the trapezoidal rule on the saved time grid, including any interpolated cycle endpoints. It does not reconstruct the solver's internal integration stages. The output contains the whole-cycle endpoint residual, per-interval residuals, their maximum and RMS, the sum of their absolute values, and maximum absolute cumulative residual. A small total can result from cancellation of larger interval residuals. The command supplies **no pass threshold**; residuals can reflect output sampling, integration choices, field selection, unit errors or model behavior. They do not establish physiological or clinical correctness.

`cardiac-balance` requires the original completed 0D run and its cycle report. It checks run and cycle hashes and reconstructs the cycle table from the run before calculating. The new directory contains `balance.csv` with each interval and `cardiac-balance.json` with assumptions, provenance and hashes. Hashes do not authenticate the source or establish which dynamic libraries ran. Unix outputs are owner-only; the data are not de-identified, and this is not an approved identifiable-patient-data workflow.

## Synthetic example

First run the [four-chamber cycle example](cardiac-cycle.md#synthetic-four-chamber-example), producing `/private/path/four-chamber-run` and `/private/path/cardiac-cycle`. Then use a new output path:

```sh
./target/release/hemo-sim cardiac-balance \
  --run /private/path/four-chamber-run --cycle /private/path/cardiac-cycle \
  --inflow-field flow:mitral:left_ventricle --inflow-sign 1 --outflow-sign 1 \
  --flow-time-to-volume 1 --provenance 'synthetic numerical balance; units unverified' \
  --output /private/path/cardiac-balance
python3 scripts/audit_cardiac_balance_demo.py /private/path/four-chamber-run \
  /private/path/cardiac-cycle /private/path/cardiac-balance
```

The conversion factor `1` is an assumption for this numerical example; the source units are unverified. On the locally tested synthetic case, the 688 intervals had a whole-cycle endpoint residual of approximately `4.55e-13` and a maximum absolute interval residual of `0.00870` in the asserted volume units. The sum of absolute interval residuals was `0.0512`. An independent audit checked each interval against the raw solver CSV and recomputed these summaries; the [evidence record](evidence/cardiac-balance.json) retains hashes and results. No clinical conclusion follows from either value. The earlier [four-chamber cross-solver endpoint failure](svzerod-four-chamber-30-cycle-plan.md) remains unresolved.

For actual medical applications, correct fields, measurement locations, units, model parameters and solver accuracy require independent validation. A balance check is not patient-specific calibration, an uncertainty analysis, or a clinical validation.
