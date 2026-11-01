# From measured vessel sections to svOneDSolver

This research workflow takes the `geometry.json` section measurements produced by `prepare-vessel` and prepares a vessel model from a caller-supplied svOneDSolver text template. It is a bridge to an existing solver, not automatic patient modeling or a 3D heart simulation.

In v1 configuration, for lengths `L_i` and section areas `A_i`, it sets total length `L = sum(L_i)` and a constant equivalent area `A = sqrt(L / sum(L_i/A_i²))`. With the same viscosity, this preserves the **steady circular Poiseuille resistance** of the section series. It does not preserve local taper, pulse propagation, curvature, branching, noncircular effects or wall mechanics. The generated nodes are placed on an artificial straight axis, not in the image coordinate frame. The template's material, inflow, outlet, solver settings and other parameters are left as supplied. The tool does not validate their units or physiology.

## Reproduce the synthetic image workflow

Build `hemo-viewer` and `hemo-sim`, and provide a trusted compatible svOneDSolver executable (`ONED`). The four output paths below must be new:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer segment --demo \
  --config examples/segmentation-demo.json --output /private/path/segmented
./target/release/hemo-sim prepare-vessel \
  --surface /private/path/segmented/surface.vtp \
  --config examples/svzerod/dicom-demo-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/measured
./target/release/hemo-sim prepare-1d \
  --geometry /private/path/measured/geometry.json \
  --template examples/svoned/tube_rcr_tolerance_1e-6.in \
  --config examples/svoned/synthetic-geometry-config.json --output /private/path/one-d-case
./target/release/hemo-sim run-1d --solver "$ONED" \
  --case /private/path/one-d-case/case.in --output /private/path/one-d-run \
  --units unverified --provenance 'synthetic DICOM and synthetic boundary conditions'
python3 scripts/audit_prepared_oned_demo.py /private/path/segmented /private/path/measured /private/path/one-d-case /private/path/one-d-run
```

The demo DICOM, segmentation, selected path, material, initial and boundary conditions are synthetic. The conversion config asserts `100` case length units per metre and `10000` case area units per square metre for the example's centimetre-based geometry. It does not verify the units of the other parameters. The template changes the upstream Newton tolerance from `1e-8` to `1e-6`; it is not an exact upstream reproduction. The intermediate 0D case is required by the current section-measurement command but is not used as the 1D input.

## Use supplied geometry

Follow [surface measurement](surface-vessel-case.md) first and select the source, path, sections, coordinate frame and phase explicitly. `prepare-1d` accepts v1–v3 `geometry.json` reports and a template with exactly one segment and two distinct nodes, no joints, inline tables and `OUTPUT TEXT`. It overwrites only the segment length, its two reference areas, and both node coordinates; it strips template comments from the generated file so old analytic claims cannot be mistaken for the new model. The original template is retained. The material, parameters, boundary conditions, and solver settings are the user's responsibility. An arbitrary existing network, local area profile, boundary inference or unit conversion for the remaining inputs is not supported.

Provide a JSON config following `synthetic-geometry-config.json` with positive `length_case_units_per_m` and `area_case_units_per_m2`, a unit assertion and provenance. The report records source and output hashes, conversion factors, section count, effective area and length. The full geometry, config, template and generated case are copied to the new owner-only directory on Unix. Hashes identify bytes but do not authenticate provenance or establish correct registration. Geometry and hashes may contain or reveal sensitive information; this is not an approved identifiable-patient-data workflow.

## Retain the measured section areas

A v2 configuration instead creates one straight, constant-area segment for each measured section, with serial solver joints. It retains each supplied section length and area rather than applying the one-vessel equivalent area:

```sh
./target/release/hemo-sim prepare-1d \
  --geometry /private/path/measured/geometry.json \
  --template examples/svoned/tube_rcr_tolerance_1e-6.in \
  --config examples/svoned/synthetic-sections-config.json --output /private/path/section-case
./target/release/hemo-sim run-1d --solver "$ONED" \
  --case /private/path/section-case/case.in --output /private/path/section-run \
  --units unverified --provenance 'synthetic sections and synthetic boundary conditions'
```

The v2 config adds an explicit `elements_per_section` and permits 1–64 measured sections. The entire input and output must also satisfy the [solver runner's bounds](svoned-cli.md). The template must contain one segment, two nodes, no joints, and `NONE 0 0 0` for its segment-loss settings; the original inlet and final outlet conditions are retained, and intermediate `NOBOUND` connections and joints are generated. The solver applies the same template material to every segment. Reported `area_in_case_units` is the equivalent-area summary for comparison; the individual `piecewise_sections` entries record the areas actually used. Original geometry, case template and configuration are retained and hashed.

Section measurements are interpreted in report order. Areas are piecewise constant, with abrupt changes at joints, and the nodes are placed on a synthetic straight axis. This does not reproduce the original 3D path, branching, gradual taper, area uncertainty, or spatially varying material. The caller must verify registration, selected sections, units, material and physiological boundaries. The v1 equivalent model remains available unchanged.

In the synthetic three-section example, 4, 8 and 16 elements per section all completed, without logged errors or warnings, and passed the [declared joint and sampled-mesh checks](section-network-plan.md). The 8-element run was observed before that check was written. Comparisons cover only the final saved state of this steady-input example, so they are not temporal or general convergence evidence. The approximate Poiseuille inlet-pressure difference was `0.00131 dyn/cm²`; discontinuous area joints and the solver's wall law are not represented in that reference.

## Evidence and remaining work

The synthetic DICOM → segmentation → surface → three section measurements → prepared case → pinned svOneDSolver run completed 1,000 steps with no logged errors or warnings. An independent audit checked the surface and case hash chain, all 102 normalized CSV rows against the raw fields, the effective-area calculation and a quasi-rigid analytic inlet pressure. The calculated `10008.2043039` and solver `10008.2034418` differed by `8.62e-8` relative. The example has assumed boundary values and a high-stiffness wall; this is a plumbing and approximate steady-limit check, not an accuracy estimate for physiological flow.

The original upstream tube input with tolerance `1e-8` was found to log Newton failures despite its zero process exit and plausible endpoint values. The runner now rejects such logs. Even a run with no detected error is not proof of convergence or correctness. A full clinical workflow still needs real registered anatomy and segmentation review, verified physical units, time-varying measurements and boundary conditions, quantified uncertainty, spatial and temporal convergence, independent physiological validation, and application-specific clinical validation. Direct external segmentation-tool compatibility also remains unverified.
