# Replay 0D pressure as a dynamic solid load

`hemo-sim electrical-dynamics` can use a recorded pressure field from a completed `hemo-sim` svZeroDSolver run to drive a fixed-direction traction on the reference surface of the active solid. This is a **one-way research preview**: the 0D solver is not rerun or affected by solid motion, and the applied load is not follower pressure on a moving chamber. The included case is synthetic and is not for diagnosis or treatment.

## Run the synthetic example

Build `hemo-sim`, prepare an electrical run as in [the electrical instructions](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-cli.md), and run the four-chamber example with a trusted svZeroDSolver executable as in [the 0D instructions](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svzerod-cli.md). Choose a new output directory:

```sh
./target/release/hemo-sim electrical-dynamics \
  --mesh examples/electrical/br77-slab-r2.vtu \
  --electrical-run /private/path/electrical-run \
  --circulation-run /private/path/four-chamber-run \
  --config examples/electrical/br77-svzerod-traction.json \
  --output /private/path/loaded-solid-run
```

The supplied example chooses `pressure:left_ventricle:aortic` from the synthetic 0D model, applies it in the +x direction to one slab face, and runs 0.1 seconds. Its stated time and pressure transforms are **arbitrary illustrative assertions**, not verified conversions for the 0D model. The 0D inputs themselves have unverified units and are not a patient-specific heart. The electrical simulation ends at 0.02 s, and subsequent motion assumes no further activation. A nonzero initial imported pressure is applied immediately to a zero-displacement, zero-velocity solid, creating an initial acceleration; it is not a preloaded equilibrium.

## Select and interpret a source

Copy the example JSON and set `circulation_traction` explicitly:

- `field` is an exact existing 0D field name beginning with `pressure:`. The source must be a completed `hemo-sim` 0D run, including its case, source, execution receipt and output CSV. Their identities and the source solver identity are checked and recorded; hashes are not authentication.
- Transforms are `mechanics_time_s = source_time * time_scale_s_per_unit + time_offset_s` and `pressure_pa = source_value * pressure_scale_pa_per_unit + pressure_offset_pa`. Scales must be positive and finite, offsets finite. Unit labels and provenance are caller assertions, not validation. Values after transformation must be finite with absolute value at most 1 MPa throughout the saved source.
- Source times must stay strictly increasing after transformation and cover the **entire** mechanics interval. Pressure is linearly interpolated at each mechanics step; no extrapolation or automatic cycle wrapping occurs. Endpoint discrepancies up to `64 * f64::EPSILON` seconds are snapped to the endpoint to account for floating-point time accumulation. Choose the phase, conversion and sign deliberately.
- `direction` is a unit vector and `box_min_m`/`box_max_m` select reference boundary triangles whose three vertices lie in the box. A positive pressure acts in that fixed direction; a negative transformed value reverses it. Verify face count, reference area and resultant per pascal in the receipt. No anatomical surface registration or pressure-normal computation is performed.

This option requires `--circulation-run` and cannot be combined with `surface_traction`. The initial scalar is used to initialize acceleration. `load_trace.csv` records the interpolated pressure and integrated resultant at each step; its hash and the 0D receipt, case, solver and CSV hashes are in the mechanical `run.json`. The original source run is not copied into the output. Existing geometry, material, work and time bounds still apply. Inputs and outputs can contain sensitive information; this preview is not an approved identifiable-patient-data workflow.

## Evidence and remaining work

The [synthetic workflow study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/circulation-electrical-mechanics-plan.md) independently checked the source CSV, pressure interpolation, surface forces, dynamic balance and work at each saved step. It used an actual svZeroDSolver output with synthetic, unverified-unit inputs; it does not validate physiology or independent solver accuracy. Full heart geometry, calibrated units, surface-normal follower pressure, two-way blood/solid coupling, a patient-data workflow, uncertainty and application-specific clinical validation remain open.
