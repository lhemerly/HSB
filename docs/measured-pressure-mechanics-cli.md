# Prescribed pressure measurements for the active solid

`hemo-sim electrical-dynamics` accepts a local pressure time series and replays it as a fixed-direction traction on a selected reference surface of the experimental solid. This is a research preview. It is not a patient-specific heart model, pressure normal to a moving chamber, a two-way circulation coupling, or software for diagnosis or treatment.

## Run the synthetic example

Build `hemo-sim` and create the synthetic electrical run as described in [the electrical instructions](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-cli.md). Then choose a new output directory:

```sh
./target/release/hemo-sim electrical-dynamics \
  --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /private/path/electrical-run \
  --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
  --config examples/electrical/br77-measured-pressure.json \
  --output /private/path/measurement-solid-run
```

The example is fabricated: its pressure values, uncertainty figures, scale, solid, and selected surface are not physiological inputs. The electrical run ends at 0.02 s; the example explicitly assumes no later activation. A nonzero initial pressure starts from zero solid displacement and velocity and creates an initial acceleration; it is not a preloaded equilibrium.

## Supply a waveform

The input is UTF-8 CSV with the exact header `time,value` or `time,value,stddev`. Each subsequent row is numeric, finite and strictly increasing in time; a supplied standard deviation must be positive. At least two samples are required. The file is bounded to 1,000,000 bytes and 30,000 rows. Do not include names or other identifiers: inputs, outputs, provenance labels and hashes may contain or link sensitive information. This preview is not an approved workflow for identifiable patient data.

Copy the example configuration and set `measurement_traction`:

- `time_scale_s_per_unit` and `time_offset_s` define `mechanics_time_s = input_time * scale + offset`. `pressure_scale_pa_per_unit` and `pressure_offset_pa` define `pressure_pa = input_value * scale + offset`. Both scales must be positive and all transforms finite. The source unit labels and `source_provenance_asserted` are required caller assertions; the software cannot verify them.
- `box_min_m` and `box_max_m` select boundary triangles wholly inside the box, in the mesh's metre-coordinate frame. `direction` is a unit vector. Pressure is a fixed-direction force per undeformed area; positive pressure acts in that direction and negative pressure reverses it. Inspect the recorded face count, area and resultant per pascal. This selection does not establish registration or anatomy.
- Transformed source times must cover the entire mechanics interval. Linear interpolation is used at every step; there is no cycle wrapping or extrapolation. A discrepancy of at most `64 * f64::EPSILON` seconds at an endpoint is snapped to that endpoint to handle floating-point time accumulation. Values after pressure conversion must stay finite with absolute value at most 1 MPa throughout the input.

Use `--pressure-data` with `measurement_traction`; do not combine it with `--circulation-run`, `circulation_traction`, or `surface_traction`. The source is read and validated before output creation, and is not copied into the result. Keep the original privately for reproduction. `run.json` records its SHA-256, number of samples, unit and provenance assertions, transform, whether standard deviations were supplied, and their minimum and maximum **in source pressure units**. Hashes detect changes but do not authenticate the data. `load_trace.csv` records the nominal interpolated pressure and total resultant per step, with its own hash.

The default run does not propagate supplied standard deviations into motion. Optional [coherent pressure-shift scenarios](measured-pressure-sensitivity-cli.md) show the effect of selected perturbations, but do not establish a probability distribution or confidence intervals and do not account for temporal correlation or model error. Mechanical material, anatomy, registration, activation, initial state, phase and pressure direction are also uncertain caller choices. The computation and output bounds in [the dynamic runner](electrical-dynamics-cli.md) continue to apply.

## Evidence

The [synthetic study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/measured-pressure-mechanics-plan.md) checks interpolation, source identity, geometry, forces, energy and work. It also compares the measurement and 0D replay paths using the same synthetic waveform. These checks do not establish accuracy for real measurements or validate a medical application.
