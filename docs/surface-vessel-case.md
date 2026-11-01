# Surface-derived vessel resistance for a 0D case

This research command measures a caller-selected cross-section of a segmented surface and uses that measurement to replace **one** existing svZeroDSolver `BloodVessel` resistance. It produces a normal solver case, so the existing runner and solver do the simulation. No segmentation, anatomical labeling, centerline, vessel length, viscosity, boundary condition, pressure reference or unit conversion is inferred.

The model is one uniform, rigid, circular-equivalent tube with steady fully developed Poiseuille resistance. From measured area `A` in m², caller-supplied length `L` in m, and dynamic viscosity `μ` in Pa·s, the approximation is `R = 8πμL/A²` in Pa·s/m³. It does not represent a noncircular section's exact resistance, a tapered or curved vessel, stenosis losses, pulsatility, wall motion, blood rheology or the rest of the circulation. This is a geometry-informed modeling assumption, not a medical prediction. svZeroDSolver's [BloodVessel documentation](https://simvascular.github.io/svZeroDSolver/class_blood_vessel.html) describes the resistance as one parameter in a potentially richer vessel element.

## Synthetic example

Build the runner and use the included synthetic tube, setup and R–RCR case. Choose new private paths for both output directories:

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim prepare-vessel \
  --surface examples/svzerod/synthetic-tube.stl \
  --config examples/svzerod/synthetic-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/prepared
./target/release/hemo-sim --solver /path/to/svzerodsolver \
  --case /private/path/prepared/case.json --output /private/path/run \
  --units unverified --provenance 'synthetic tube and synthetic boundary conditions'
```

The example uses synthetic geometry and boundary conditions. The length, viscosity, unit factor and 10% area range are illustrative inputs, not patient measurements. The original R–RCR case's numerical units are unverified; the example's `1e-6` resistance conversion is an arbitrary modeling convention, not a verified conversion for that case. The case remains unsuitable for physiological interpretation.

`prepared` contains `case.json`, an exact copy of the supplied `source-case.json` and `setup.json`, and `geometry.json`. The report records the selected section, derived resistance, original and replaced values, surface/setup/source/prepared hashes, and the caller's frame, acquisition phase and provenance descriptions. The prepared-case hash can be checked against the simulation receipt's source-case hash to link preparation with a run. Hashes identify bytes; they do not authenticate them or establish that the surface came from a particular image. Files include geometry, possible identifiers in caller text, and model details. They are created owner-only on Unix, but this is not an approved identifiable-patient-data workflow.

## Use a segmented surface

Provide an STL, PLY or VTP file and a setup JSON based on the example. Formats and metadata support are limited by the existing [mesh parser](io-formats.md); verify a particular external tool's export and coordinate transform before relying on it. A 3D Slicer export has not been tested. `surface_scale_to_m` converts source coordinates to metres. `plane_origin_m` is both the plane point and the seed selecting the desired cross-section; it must be in the scaled surface coordinate frame. `plane_normal` gives the plane direction and is normalized. `section_tolerance_m` is an explicit numerical tolerance, not an uncertainty estimate. The surface and chosen plane must satisfy the conservative [section algorithm's restrictions](cross-section-area-plan.md#native-use-and-limits); multiple disjoint contours are accepted only when exactly one contains the seed. A selected contour is not proof that it represents the intended vessel.

The caller supplies `vessel_length_m`, `viscosity_pa_s`, zero-based `vessel_index`, `resistance_case_units_per_si`, a case-unit description and provenance. The conversion factor means `case resistance = resistance in Pa·s/m³ × resistance_case_units_per_si`; confirm it and every other unit and boundary condition independently. The selected entry must already be a `BloodVessel` with numeric `R_poiseuille`. Only that value is changed; vessel-length metadata, capacitance, inductance, stenosis terms and all boundary conditions remain as supplied in the original case. The runner still labels the case units `unverified`.

Optional `area_relative_range` is a caller-chosen fractional interval around the measured area, strictly below 1. The report propagates that interval through the tube formula with all other inputs held fixed. It also writes `case-low-resistance.json` and `case-high-resistance.json` with their hashes so the endpoints can be run separately; low resistance corresponds to high area. It is a one-at-a-time sensitivity illustration, **not** a confidence interval or an estimate of segmentation error. A missing or null range records no range or endpoint cases.

## Evidence and limits

For the synthetic 32-sided tube, the measured section matches its independently calculated inscribed-polygon area (`7.80361288064513e-5 m²`), and the calculated SI resistance matches the circular-equivalent formula. The generated case ran in native svZeroDSolver for 2,001 time points; an independent calculation of the `P_in - P_out = RQ` residual gave a maximum `2.81e-12` in the case's unverified numerical pressure units. This is a numerical plumbing check with prescribed synthetic inputs, not a general flow or physical validation. Tests also cover owner-only output, a section through vertices, invalid ranges and non-overwriting behavior.

The same path ran on the first of five previously defined sections of the public VMR aortic surface described in the [cross-section study](cross-section-area-plan.md). The source coordinate conversion (`0.01 m` per source unit), length (`0.04 m`), viscosity (`0.004 Pa·s`) and case conversion (`1e-6`) were assumed, not verified patient parameters. The selected section had two disjoint contours, with area `0.0007173643896774957 m²`; the same section previously matched an independently reconstructed contour to `3.26e-19 m²` absolute. The resulting case and both cases from an assumed ±10% area range each completed 2,001 solver samples. Their `P_in - P_out - RQ` residuals were at most `3.72e-12` in unverified source numerical units. Surface selection, geometry interpretation, boundary conditions and the patient application are not validated by this check. Public reference data and coordinates stay local under their research terms.

Next steps include an actual external segmentation-tool export, image-to-surface identity and coordinate verification, multiple measured sections and centerline length, physiological measurements and model calibration, independent validation and uncertainty analysis. The command does not provide those capabilities.
