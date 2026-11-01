# Surface-derived vessel resistance for a 0D case

This research command measures caller-selected cross-sections of a segmented surface and uses those measurements to replace **one** existing svZeroDSolver `BloodVessel` resistance. It produces a normal solver case, so the existing runner and solver do the simulation. No segmentation, anatomical labeling, centerline, viscosity, boundary condition, pressure reference or unit conversion is inferred.

The model is a series of locally uniform, rigid, circular-equivalent tubes with steady fully developed Poiseuille resistance. For each measured area `A` in m², associated segment length `L` in m, and caller-supplied dynamic viscosity `μ` in Pa·s, the approximation sums `8πμL/A²` in Pa·s/m³. A single-section setup uses one caller-supplied length; a path setup uses midpoint sections and lengths derived from the supplied polyline. It does not represent a noncircular section's exact resistance, entrance or curvature effects, stenosis losses, pulsatility, wall motion, blood rheology or the rest of the circulation. This is a geometry-informed modeling assumption, not a medical prediction. svZeroDSolver's [BloodVessel documentation](https://simvascular.github.io/svZeroDSolver/class_blood_vessel.html) describes the resistance as one parameter in a potentially richer vessel element.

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

Provide an STL, PLY or VTP file and a setup JSON based on an example. Formats and metadata support are limited by the existing [mesh parser](io-formats.md); verify a particular external tool's export and coordinate transform before relying on it. A 3D Slicer export has not been tested. `surface_scale_to_m` converts source coordinates to metres. In a v1 setup, `plane_origin_m` is both the plane point and the seed selecting the desired cross-section; it must be in the scaled surface coordinate frame. `plane_normal` gives the plane direction and is normalized. `section_tolerance_m` is an explicit numerical tolerance, not an uncertainty estimate. The surface and chosen plane must satisfy the conservative [section algorithm's restrictions](cross-section-area-plan.md#native-use-and-limits); multiple disjoint contours are accepted only when exactly one contains the seed. A selected contour is not proof that it represents the intended vessel.

The caller supplies `viscosity_pa_s`, zero-based `vessel_index`, `resistance_case_units_per_si`, a case-unit description and provenance. A v1 setup also requires `vessel_length_m`. The conversion factor means `case resistance = resistance in Pa·s/m³ × resistance_case_units_per_si`; confirm it and every other unit and boundary condition independently. The selected entry must already be a `BloodVessel` with numeric `R_poiseuille`. Only that value is changed; vessel-length metadata, capacitance, inductance, stenosis terms and all boundary conditions remain as supplied in the original case. The runner still labels the case units `unverified`.

For a path-based v2 setup, see [the synthetic path example](../examples/svzerod/synthetic-centerline-vessel-setup.json). Use `centerline_points_m` for an ordered list of 2–129 points in the same metre-valued frame as the scaled surface, and `maximum_segment_length_m` for the desired sampling limit; omit the v1 plane and length fields. Each polyline edge is divided into equal parts no longer than that limit, and a plane normal to the edge is measured at each midpoint. At most 128 sections are permitted. Every section must succeed; there is no clearance-circle fallback. The setup stores the path and the report stores each measured section and associated length. It does not check that the entire path stays inside the vessel between sampled planes, smooth sharp bends, or handle branches automatically. Interpolation and path discretization affect both length and measurements.

To try the included path example, substitute `examples/svzerod/synthetic-centerline-vessel-setup.json` for the v1 setup in the command above. It measures four sections of the same synthetic tube. The selected 0D vessel receives the total serial resistance; this is not a spatially resolved 1D or 3D simulation.

## Import a VTP centerline

A v3 setup selects a line directly from a VTK PolyData `.vtp` file, including the compressed VMTK reference format tested below. First list the zero-based line indices and point counts, then choose the line and interval independently. The listing includes the source SHA-256, which can link repeated uses of a file:

```sh
./target/release/hemo-sim list-centerlines examples/svzerod/synthetic-centerline.vtp
./target/release/hemo-sim prepare-vessel \
  --surface examples/svzerod/synthetic-tube.stl \
  --centerline examples/svzerod/synthetic-centerline.vtp \
  --config examples/svzerod/synthetic-vtp-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/prepared-vtp
```

The [v3 setup](../examples/svzerod/synthetic-vtp-vessel-setup.json) explicitly supplies `centerline_line_index`, inclusive zero-based `centerline_start_index` and `centerline_end_index`, positive `centerline_stride`, and `centerline_scale_to_m`. The stride selects points from the start; the end is always added if it is not reached exactly. Selection connects those points by straight chords, which can shorten a curved path. At most 129 points and 128 measured sections are allowed. Choose an interval and stride that preserve the anatomy and check sensitivity to sampling; the tool does not choose paths or anatomical branches. Do not mix the v1 or v2 geometry fields with v3.

The VTP and surface scales are independent, and **neither coordinate frame nor registration is inferred**. Inputs must already be registered to the same frame after scaling. The reader accepts one serial PolyData piece containing line cells, rejects mixed cell types and external piece references, and does not import radii or labels. Other files or encodings may be rejected. VTP source hash, line selection, selected indices and scaled coordinates are recorded in `geometry.json`; the source file itself is not copied. Retain it privately if reproducibility is needed. Hashes and selected coordinates may be sensitive and do not authenticate the source or prove registration.

Optional `area_relative_range` is a caller-chosen fractional interval around each measured area, strictly below 1. The report applies the same fractional change simultaneously to all sections and propagates it through the tube formula with all other inputs held fixed. It also writes `case-low-resistance.json` and `case-high-resistance.json` with their hashes so the endpoints can be run separately; low resistance corresponds to high area. It is a sensitivity illustration, **not** a confidence interval or an estimate of segmentation error. A missing or null range records no range or endpoint cases.

## Evidence and limits

For the synthetic 32-sided tube, the measured section matches its independently calculated inscribed-polygon area (`7.80361288064513e-5 m²`), and the calculated SI resistance matches the circular-equivalent formula. The generated case ran in native svZeroDSolver for 2,001 time points; an independent calculation of the `P_in - P_out = RQ` residual gave a maximum `2.81e-12` in the case's unverified numerical pressure units. This is a numerical plumbing check with prescribed synthetic inputs, not a general flow or physical validation. Tests also cover owner-only output, a section through vertices, invalid ranges and non-overwriting behavior.

The same path ran on the first of five previously defined sections of the public VMR aortic surface described in the [cross-section study](cross-section-area-plan.md). The source coordinate conversion (`0.01 m` per source unit), length (`0.04 m`), viscosity (`0.004 Pa·s`) and case conversion (`1e-6`) were assumed, not verified patient parameters. The selected section had two disjoint contours, with area `0.0007173643896774957 m²`; the same section previously matched an independently reconstructed contour to `3.26e-19 m²` absolute. The resulting case and both cases from an assumed ±10% area range each completed 2,001 solver samples. Their `P_in - P_out - RQ` residuals were at most `3.72e-12` in unverified source numerical units. Surface selection, geometry interpretation, boundary conditions and the patient application are not validated by this check. Public reference data and coordinates stay local under their research terms.

For v2, a synthetic linearly tapered 32-sided tube has an analytically integrable circular-equivalent resistance based on its polygonal sections. With 4, 8, 16 and 32 equally spaced midpoint sections, relative errors were `0.03282`, `0.008531`, `0.002155` and `0.0005401`, respectively. Reversing that straight path preserved the estimated resistance. This is convergence for one synthetic geometry and one simplified formula, not validation of real flow.

As a separate plumbing check, four fixed points at 15%, 20%, 25% and 30% of the first supplied VMTK reference polyline were connected by straight chords on the same public aortic surface. With the same unverified source scale and assumed viscosity/case conversion as above and a 0.01 m maximum section length, the command produced four accepted sections, a 0.0295042 m chordal path and a `5965.16 Pa·s/m³` approximate resistance. An independent contour reconstruction matched all four section areas, with a maximum difference of `3.26e-19 m²`; a separate arithmetic sum reproduced the recorded path length and resistance. The generated case completed 2,001 solver samples with a maximum `P_in - P_out - RQ` residual of `2.78e-12` in unverified case units. This is a short partial path from an algorithmic reference, with synthetic boundary conditions; it does not establish real anatomy, flow or patient accuracy.

The v3 importer was tested on that pinned, compressed VMTK reference: an independently implemented Python decoder agreed on all 1,870 source points, four line cells and 1,870 connectivity indices. Selecting indices 68–136 of line 0 with stride 23 reproduced the intended four source points, and the resulting case completed 2,001 native solver samples with pressure-drop residual at most `3.32e-12` in unverified case units. The previous manually prepared path converted its coordinates through float32; the v3 importer converts the original float32 values to float64 before scaling, resulting in a `5.42e-9` relative resistance difference in this example. A separate `vtkio` 0.6.3 check agreed on the included uncompressed synthetic VTP, but **failed to read the public compressed file** with an incomplete-deflate-stream error. This is a compatibility observation, not evidence of general interoperability.

To reproduce the independent public-file check with the pinned files described in [the reference documentation](centerline-validation.md#public-aortic-fixture), create a new private path for `REFERENCE`:

```sh
python3 scripts/generate_vmr_centerline_reference.py "$CENTERLINE_VTP" "$REFERENCE"
cargo run --release -p hemo-io --example verify_vtp_lines --locked -- "$CENTERLINE_VTP" "$REFERENCE"
```

The Python decoder requires NumPy and the reference contains coordinates. The application itself uses Rust and requires neither Python nor NumPy at runtime.

Next steps include an actual external segmentation-tool export, image-to-surface identity and coordinate verification, broader centerline-file interoperability, branched networks, physiological measurements and model calibration, independent validation and uncertainty analysis. The command does not provide those capabilities.
