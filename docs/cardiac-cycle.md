# Summarize a 0D cardiac cycle

`hemo-sim cardiac-cycle` summarizes one explicitly selected model period from a completed svZeroDSolver run. It exports a time-aligned pressure–volume–flow table and reports sampled volume and pressure extrema, volume swing, volume swing as a percentage of maximum volume, and forward, reverse and net flow integrals. It is a research summary of the selected signals, not a clinical measurement or a validated heart model.

The caller selects the volume, pressure and flow fields and a chamber label. The program checks that the fields exist and share the solver time grid; it does **not** prove that they represent the same chamber, valve, location or physiological phase. It reads `cardiac_period` from the case and takes one period beginning at `--start`, with linear interpolation at the interval boundaries and no extrapolation. The chosen period and start must be appropriate for the case. Volume must remain positive in the sampled window.

`volume_swing = maximum sampled volume − minimum sampled volume`, and `volume_swing_fraction_percent = 100 × volume_swing / maximum sampled volume`. These are extrema in the selected window, including interpolated endpoints; the true continuous extrema may occur between samples. The fraction is **not automatically a clinical ejection fraction**: the model, chosen fields, period, timing, valve behavior and units require independent validation. The report includes volume at the start and end so the caller can inspect cycle closure; it does not declare that the simulation has reached periodic steady state.

Flow integrals use piecewise-linear interpolation, splitting intervals at zero. Positive and negative flow are called forward and reverse **according to the selected field's sign convention**. Integral units are the asserted flow unit multiplied by the asserted time unit. There is no unit conversion or automatic equivalence to the volume unit. Forward flow need not equal the volume swing, especially with reverse flow or simultaneous inflow. Confirm field orientation and units independently.

A separate [volume-balance report](cardiac-balance.md) can compare the selected volume and outflow with one caller-selected inflow and expose local as well as total residuals.

The command rechecks the source case and output hashes using the existing [0D run reader](svzerod-cli.md), then writes `cycle.csv` (`time,volume,pressure,flow`) and `cardiac-cycle.json` with source hashes, field selections, labels, interval and numerical summaries. Unit labels and provenance are caller assertions, and hashes do not authenticate data or executable identity. The new directory and files are owner-only on Unix; outputs can contain sensitive data and are not de-identified. This preview is not an approved identifiable-patient-data workflow.

## Synthetic four-chamber example

The included example is adapted from an svZeroDSolver regression case with four simplified chambers and valves. Its input units and physiology have not been independently established. The following selects its last modeled period and explicitly labels all units unverified:

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim --solver /path/to/svzerodsolver \
  --case examples/svzerod/four-chamber.json --output /private/path/four-chamber-run \
  --units unverified --provenance 'synthetic upstream four-chamber case'
./target/release/hemo-sim cardiac-cycle --run /private/path/four-chamber-run \
  --chamber left_ventricle --volume-field Vc:left_ventricle \
  --pressure-field pressure:left_ventricle:aortic --flow-field flow:left_ventricle:aortic \
  --start 19.98114985837 --time-unit unverified_time --volume-unit unverified_volume \
  --pressure-unit unverified_pressure --flow-unit unverified_flow \
  --provenance 'synthetic upstream four-chamber example' --output /private/path/cardiac-cycle
python3 scripts/audit_four_chamber_cycle.py /private/path/four-chamber-run /private/path/cardiac-cycle
```

The specified start is `29 × cardiac_period` for this exact input, not a general default. Choose a different start and fields explicitly for another case. The numerical report uses unverified source units; its values should not be interpreted as patient physiology.

## Evidence and remaining work

The local native solver completed the 30-cycle case, and the Rust report contained 689 aligned samples for the final selected period. An independent calculation checked each exported value against the raw solver CSV and recomputed extrema, volume swing and both signed flow integrals. Unit tests cover zero-crossing integration, interpolated window boundaries, invalid volumes, changed inputs and out-of-range windows. The [evidence record](evidence/cardiac-cycle.json) retains hashes and results. This verifies report arithmetic for synthetic data, not the model's physiological accuracy or the visual appearance of any plot. The earlier [30-cycle cross-solver comparison](svzerod-four-chamber-30-cycle-plan.md) still fails its declared endpoint gate.

Validated parameter estimation, real measurements, uncertainty, robust 3D mechanics, electrical activation, their coupling and application-specific clinical validation remain open.
